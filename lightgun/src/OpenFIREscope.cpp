/*!
 * @brief UART link with the SCOPE / Collegamento UART con lo SCOPE.
 * @copyright Alessandro Satanassi, 2026, GNU Lesser General Public License
 *
 * EN: How it works: the SCOPE asks, the gun answers (the SCOPE can be switched on at any time).
 *  1. Begin(), after the USB or dongle connection: if the two pins are set it opens the UART, never closed again.
 *     Before Begin() the UART is closed: what the SCOPE sends is lost and the SCOPE tries again by itself.
 *  2. The SCOPE sends Present every second until it has the player, then every 3 s. At every Present the gun
 *     answers with the player, once (a lost answer is covered by the next Present) and scope_present = true.
 *     Present of a SCOPE without the player yet (just switched on): the next roll is sent at once, also unchanged.
 *     No Present for 10 s (SCOPE switched off): scope_present = false, no more rolls.
 *  3. SendRoll(), at every camera frame: the roll in degrees, only when it changes and at most every 15 ms,
 *     plus the last one once more 50 ms after the last change. No answer is awaited.
 *  4. The reception does not poll: onReceive() is called by the UART task of the core when bytes arrive, so the
 *     loops of the gun never wait. A frame goes out with a single write(), whole: the answer from the UART task
 *     never mixes with a roll from the loop.
 *  5. SetStandby(), from the standby of the gun: before the S3 sleeps, Display 0 and Sleep 3 times each, and the
 *     Presents are not answered (an answer would wake the C5 again). At the wake-up of the gun, and in Begin() (the
 *     gun may have restarted while the SCOPE slept), WakeScope(): Wake and Display ON 6 times, 5 ms apart. The first
 *     edges only wake the C5 and are lost, a later copy is read.
 * IT: Come funziona: chiede lo SCOPE, risponde la pistola (lo SCOPE si puo' accendere in qualsiasi momento).
 *  1. Begin(), dopo il collegamento USB o dongle: se i due pin sono impostati apre la UART, mai piu' chiusa.
 *     Prima di Begin() la UART e' chiusa: cio' che manda lo SCOPE si perde e lo SCOPE riprova da solo.
 *  2. Lo SCOPE manda Presente ogni secondo finche' non ha il giocatore, poi ogni 3 s. A ogni Presente la pistola
 *     risponde con il giocatore, una volta (una risposta persa la copre il Presente successivo) e scope_present = true.
 *     Presente di uno SCOPE ancora senza giocatore (appena acceso): il roll successivo parte subito, anche se uguale.
 *     Nessun Presente per 10 s (SCOPE spento): scope_present = false, niente piu' roll.
 *  3. SendRoll(), a ogni frame della camera: il roll in gradi, solo quando cambia e al massimo ogni 15 ms,
 *     piu' l'ultimo ancora una volta 50 ms dopo l'ultima variazione. Non si aspetta risposta.
 *  4. La ricezione non interroga: onReceive() la chiama il task UART del core quando arrivano byte, quindi i loop
 *     della pistola non aspettano mai. Una trama esce con una sola write(), intera: la risposta dal task UART non si
 *     mescola mai con un roll dal loop.
 *  5. SetStandby(), dallo standby della pistola: prima che l'S3 dorma, Display 0 e Sleep 3 volte ciascuno, e ai
 *     Presente non si risponde (una risposta risveglierebbe il C5). Al risveglio della pistola, e in Begin() (la
 *     pistola puo' essersi riavviata mentre lo SCOPE dormiva), WakeScope(): Sveglia e Display ON 6 volte, a 5 ms
 *     di distanza. I primi fronti risvegliano solo il C5 e si perdono, una copia successiva viene letta.
 */
#include "OpenFIREscope.h"
#ifdef ARDUINO_ARCH_ESP32

#include <Arduino.h>
#include <HardwareSerial.h>
#include <math.h>
#include <string.h>
#include "OpenFIREcommon.h"
#include "OpenFIREprefs.h"

volatile bool scope_present = false;

namespace {
constexpr uint32_t Baud = 115200;
constexpr uint8_t  Start = 0xA5;
constexpr uint8_t  ProtocolVersion = 1;

// EN/IT: gun -> SCOPE / pistola -> SCOPE
constexpr uint8_t CmdHello   = 0x01;   // protocol version; not sent any more, the SCOPE asks by itself / versione protocollo; non piu' mandato, lo SCOPE chiede da solo
constexpr uint8_t CmdPlayer  = 0x02;   // player 1-4 / giocatore 1-4
constexpr uint8_t CmdRoll    = 0x03;   // int8 degrees -90..+90, positive = clockwise as seen by the shooter / gradi int8 -90..+90, positivo = orario visto da chi spara
constexpr uint8_t CmdDisplay = 0x04;   // 0 off, 1 on / 0 spento, 1 acceso
constexpr uint8_t CmdSleep   = 0x05;   // no data: display off and light sleep of the SCOPE / senza dati: display spento e light sleep dello SCOPE
constexpr uint8_t CmdWake    = 0x06;   // WakeCode: wakes the SCOPE or cancels the entry / WakeCode: risveglia lo SCOPE o annulla l'ingresso
// EN/IT: only data of Wake: fixed value checked by the SCOPE, many edges for the UART wake-up / unico dato di Sveglia: valore fisso controllato dallo SCOPE, tanti fronti per il risveglio UART
constexpr uint8_t WakeCode   = 0x55;
// EN/IT: SCOPE -> gun / SCOPE -> pistola
constexpr uint8_t MsgPresent = 0x81;   // protocol version, firmware major, minor, patch, player known (0/1) / versione protocollo, firmware major, minor, patch, giocatore noto (0/1)
constexpr uint8_t MsgInputs  = 0x83;   // reserved: buttons, wheel / riservato: tasti, rotellina

constexpr uint8_t  MaxData = 16;
constexpr uint32_t PresentTimeoutMs = 10000;   // EN/IT: no Present for so long: SCOPE switched off / nessun Presente per tanto: SCOPE spento
constexpr uint32_t RollMinMs = 15;
// EN: the last roll sent once more this long after the last change: a lost frame is not kept while the gun is still
// IT: l'ultimo roll rimandato una volta dopo tanto dall'ultima variazione: una trama persa non resta a pistola ferma
constexpr uint32_t RollRepeatMs = 50;
// EN: Display is sent 3 times: a frame spoiled by a disturbance is not lost (the SCOPE ignores the repeats).
// IT: Display si manda 3 volte: una trama rovinata da un disturbo non va persa (lo SCOPE ignora le ripetizioni).
constexpr uint8_t  RepeatTimes = 3;
// EN: a new degree is sent only 0.1 degrees past the half: no flicker between two values
// IT: un nuovo grado si manda solo 0,1 gradi oltre la meta': niente sfarfallio fra due valori
constexpr float    RollHysteresis = 0.6f;

// EN/IT: not "Serial...": the gun has substitution macros for Serial / non "Serial...": la pistola ha macro di sostituzione per Serial
HardwareSerial scope_uart(1);

int8_t   lastRoll = 0;       // EN/IT: the SCOPE starts from 0 / lo SCOPE parte da 0
uint32_t lastRollMs = 0;
bool     rollRepeat = false; // EN/IT: last roll still to be sent once more / ultimo roll ancora da rimandare una volta
volatile uint32_t lastPresentMs = 0;   // EN/IT: last Present (UART task) / ultimo Presente (task UART)
volatile bool     rollResync = false;  // EN/IT: SCOPE just switched on: next roll at once / SCOPE appena acceso: roll successivo subito
// EN/IT: Sleep sent to the SCOPE, Wake not yet / Sleep mandato allo SCOPE, Sveglia non ancora
volatile bool     scopeSleepSent = false;

uint8_t Crc8Step(uint8_t crc, uint8_t value)
{
    crc ^= value;
    for(uint8_t bit = 0; bit < 8; ++bit)
        crc = (crc & 0x80) ? (uint8_t)((crc << 1) ^ 0x9B) : (uint8_t)(crc << 1);
    return crc;
}

void SendFrame(uint8_t type, const uint8_t *data, uint8_t length)
{
    uint8_t frame[4 + MaxData];
    frame[0] = Start;
    frame[1] = type;
    frame[2] = length;
    if(length) memcpy(&frame[3], data, length);
    uint8_t crc = 0;
    for(uint8_t i = 1; i < 3 + length; ++i) crc = Crc8Step(crc, frame[i]);
    frame[3 + length] = crc;
    scope_uart.write(frame, 4 + length);
}

void WakeScope()
{
    // EN: Space both commands so a copy can still reach the C5 after its UART resumes.
    // IT: Distanzia entrambi i comandi: una copia puo' arrivare dopo che la UART del C5 ha ripreso a ricevere.
    const uint8_t on = 1;
    rollResync = true;
    for(uint8_t i = 0; i < 2 * RepeatTimes; ++i) {
        if(i) vTaskDelay(pdMS_TO_TICKS(5));
        SendFrame(CmdWake, &WakeCode, 1);
        SendFrame(CmdDisplay, &on, 1);
    }
}

// EN: Answer to Present: the player of the gun, as the Start/Select buttons. 5th byte of Present: 0 = SCOPE without
//     player yet (just switched on), it starts from roll 0: the next roll goes at once.
// IT: Risposta al Presente: il giocatore della pistola, come i tasti Start/Select. 5o byte del Presente: 0 = SCOPE ancora
//     senza giocatore (appena acceso), parte da roll 0: il roll successivo parte subito.
void OnPresent(const uint8_t *data, uint8_t length)
{
    // EN: A Player reply during entry could wake the C5 again. / IT: Una risposta Player durante l'ingresso potrebbe risvegliare il C5.
    if(scopeSleepSent) return;
    // EN: Roll at once also at the first Present after the start of the gun, after the timeout, or after more than
    //     10 s of silence not yet noticed by SendRoll() (camera stopped): the scope may still show an old roll while
    //     the gun, still, would send nothing. The age of the previous Present is read before it is overwritten.
    // IT: Roll subito anche al primo Presente dopo l'avvio della pistola, dopo la scadenza, o dopo oltre 10 s di
    //     silenzio non ancora notati da SendRoll() (camera ferma): il mirino puo' mostrare ancora un roll vecchio mentre
    //     la pistola, ferma, non manderebbe niente. L'eta' del Presente precedente si legge prima di sovrascriverlo.
    const uint32_t previous = lastPresentMs;
    const uint32_t now = millis();
    lastPresentMs = now;
    if(length < 5 || data[4] == 0 || !scope_present || now - previous > PresentTimeoutMs) rollResync = true;
    scope_present = true;
    const char startBtn = FW_Common::playerStartBtn;
    const uint8_t player = (startBtn >= '1' && startBtn <= '4') ? (uint8_t)(startBtn - '0') : 1;
    SendFrame(CmdPlayer, &player, 1);
}

void HandleFrame(uint8_t type, const uint8_t *data, uint8_t length)
{
    switch(type) {
    case MsgPresent: OnPresent(data, length); break;
    case MsgInputs:  OF_Scope::OnInputs(data, length); break;
    default: break;   // EN/IT: unknown type: ignored / tipo sconosciuto: ignorato
    }
}

// EN: Called by the UART task of the core, not by the loops of the gun. Wrong CRC: frame discarded.
// IT: La chiama il task UART del core, non i loop della pistola. CRC sbagliato: trama scartata.
void OnReceive()
{
    static uint8_t state = 0, type = 0, length = 0, count = 0, crc = 0;
    static uint8_t data[MaxData];

    while(scope_uart.available() > 0) {
        const uint8_t b = (uint8_t)scope_uart.read();
        switch(state) {
        case 0:   // EN/IT: start / inizio
            if(b == Start) { crc = 0; state = 1; }
            break;
        case 1:   // EN/IT: type / tipo
            type = b; crc = Crc8Step(crc, b); state = 2;
            break;
        case 2:   // EN/IT: length / lunghezza
            if(b > MaxData) { state = 0; break; }
            length = b; count = 0; crc = Crc8Step(crc, b); state = length ? 3 : 4;
            break;
        case 3:   // EN/IT: data / dati
            data[count++] = b; crc = Crc8Step(crc, b);
            if(count == length) state = 4;
            break;
        default:  // EN/IT: CRC
            if(b == crc) HandleFrame(type, data, length);
            state = 0;
            break;
        }
    }
}
} // namespace

void OF_Scope::Begin()
{
    const int8_t txPin = OF_Prefs::pins[OF_Const::scope_UART_TX];
    const int8_t rxPin = OF_Prefs::pins[OF_Const::scope_UART_RX];
    if(txPin < 0 || rxPin < 0)
        return;

    // EN: Only open: from here every Present of the SCOPE gets its answer in onReceive(), nothing is awaited here.
    // IT: Solo apertura: da qui ogni Presente dello SCOPE ha la sua risposta in onReceive(), qui non si aspetta niente.
    scope_uart.onReceive(OnReceive);
    scope_uart.begin(Baud, SERIAL_8N1, rxPin, txPin);
    // EN: The gun may have restarted while the paired SCOPE was asleep. / IT: La pistola puo' essersi riavviata mentre lo SCOPE dormiva.
    if(scope_uart) WakeScope();
}

void OF_Scope::SendRoll(float angle)
{
    // EN: After SLEEP no roll: its UART edges would wake the SCOPE. At wake-up WakeScope() resyncs the roll.
    // IT: Dopo lo SLEEP niente roll: i suoi fronti sulla UART sveglierebbero lo SCOPE. Al risveglio WakeScope() risincronizza il roll.
    if(!scope_present || scopeSleepSent)
        return;
    // EN: The time of the last Present first, then millis(): a Present that arrives in between makes the difference
    //     only smaller, never a huge negative read without sign. A Present that arrives while the SCOPE is declared
    //     absent puts it back at once.
    // IT: Prima il tempo dell'ultimo Presente, poi millis(): un Presente che arriva in mezzo rende la differenza solo
    //     piu' piccola, mai un enorme negativo letto senza segno. Un Presente che arriva mentre lo SCOPE si dichiara
    //     assente lo rimette subito.
    const uint32_t seen = lastPresentMs;
    if(millis() - seen > PresentTimeoutMs) {   // EN/IT: SCOPE switched off / SCOPE spento
        scope_present = false;
        if(lastPresentMs != seen) scope_present = true;
        return;
    }

    float degrees = angle * (180.0f / (float)M_PI);
    if(degrees > 90.0f) degrees = 90.0f;
    else if(degrees < -90.0f) degrees = -90.0f;
    else if(!(degrees == degrees)) return;   // EN/IT: NaN

    const uint32_t now = millis();
    if(rollResync) {   // EN/IT: SCOPE just switched on, from roll 0: the current one at once / SCOPE appena acceso, da roll 0: quello attuale subito
        rollResync = false;
        lastRoll = (int8_t)lroundf(degrees);
        lastRollMs = now;
        rollRepeat = true;
        const uint8_t data = (uint8_t)lastRoll;
        SendFrame(CmdRoll, &data, 1);
        return;
    }
    if(fabsf(degrees - lastRoll) < RollHysteresis) {
        // EN/IT: no change: only the single repeat of the last one / nessuna variazione: solo l'unica ripetizione dell'ultimo
        if(rollRepeat && now - lastRollMs >= RollRepeatMs) {
            rollRepeat = false;
            const uint8_t data = (uint8_t)lastRoll;
            SendFrame(CmdRoll, &data, 1);
        }
        return;
    }
    if(now - lastRollMs < RollMinMs)
        return;

    lastRoll = (int8_t)lroundf(degrees);
    lastRollMs = now;
    rollRepeat = true;
    const uint8_t data = (uint8_t)lastRoll;
    SendFrame(CmdRoll, &data, 1);
}

void OF_Scope::SetDisplay(bool on)
{
    if(!scope_present)
        return;
    const uint8_t data = on ? 1 : 0;
    for(uint8_t i = 0; i < RepeatTimes; ++i)
        SendFrame(CmdDisplay, &data, 1);
}

void OF_Scope::SetStandby(bool sleep)
{
    if(sleep) {
        if(!scope_present || !scope_uart) return;
        scopeSleepSent = true;
        SetDisplay(false);
        for(uint8_t i = 0; i < RepeatTimes; ++i)
            SendFrame(CmdSleep, nullptr, 0);
        scope_uart.flush(true);   // EN/IT: send before the S3 sleeps / invia prima che l'S3 dorma
    } else if(scopeSleepSent) {
        scopeSleepSent = false;
        WakeScope();
    }
}

// EN: Reserved: inputs of the SCOPE (buttons, wheel), for future features. Runs in the UART task of the core.
// IT: Riservato: ingressi dello SCOPE (tasti, rotellina), per funzioni future. Gira nel task UART del core.
void OF_Scope::OnInputs(const uint8_t *data, uint8_t length)
{
    (void)data;
    (void)length;
}

#endif // ARDUINO_ARCH_ESP32
