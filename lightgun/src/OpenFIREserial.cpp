 /*!
 * @file OpenFIREserial.cpp
 * @brief Serial RX buffer reading routines.
 *
 * @copyright alessandro-satanassi, https://github.com/alessandro-satanassi, 2026
 * @copyright GNU Lesser General Public License
 *
 * @author [Alessandro Satanassi](alessandro@cittini.it)
 * @version V2.0
 * @date 2026
 *
 * I thank you for producing the first original code:
 *
 * @copyright That One Seong, 2025
 * @copyright GNU Lesser General Public License
 */ 

#include <Arduino.h>

#include "OpenFIREserial.h"
#include "OpenFIREprefs.h"
#include "OpenFIREFeedback.h"
#include "OpenFIRElights.h"
#include "boards/OpenFIREshared.h"
#include "OpenFIREcommon.h"

#include "OpenFIREweb.h"

// ============ [ESP32_PORT] ============
// redefinition of Serial to handle wireless serial connections / redifinizione di Serial per gestire le connessione wireless seriali
#ifdef OPENFIRE_WIRELESS_ENABLE
    extern Stream* Serial_OpenFIRE_Stream;
    #ifdef Serial
        #define AUX_SERIAL Serial
        #undef Serial
    #endif
    #define Serial (*Serial_OpenFIRE_Stream)
#endif // OPENFIRE_WIRELESS_ENABLE
// ============ [ESP32_PORT] ============
// END redefinition of Serial to handle wireless serial connections / fine redifinizione di Serial per gestire le connessione wireless seriali ========

#ifdef ARDUINO_ARCH_ESP32  // [ESP32_PORT]
    #define delay(ms) vTaskDelay(pdMS_TO_TICKS(ms))                    
#endif //ARDUINO_ARCH_ESP32


#ifdef MAMEHOOKER
namespace {
// EN: Assembles one command at a time, even if it arrives in several pieces. No heap, no waits.
//     A command that is already valid is executed at once; if its missing end arrives later
//     (F0x2x1 that becomes F0x2x10, MDx1 that becomes MDx1B) it is corrected.
// IT: Compone un comando alla volta, anche se arriva a pezzi. Niente heap, niente attese.
//     Un comando gia' valido e' eseguito subito; se la fine arriva dopo (F0x2x1 che diventa
//     F0x2x10, MDx1 che diventa MDx1B) viene corretto.
struct MameReader {
    static constexpr uint8_t DockStart = OF_Const::sDock1, DockEnd = OF_Const::sDock2;
    uint32_t last = 0;
    char data[5]{};       // everything but the number / tutto tranne il numero
    uint8_t used = 0;
    uint16_t value = 0;
    uint8_t digits = 0;   // digits received, counted up to 3 / cifre ricevute, contate fino a 3
    bool issued = false;  // already executed once / gia' eseguito una volta
    bool pending = false; // something arrived since then / da allora e' arrivato altro
    bool more = false;    // the end may still arrive / la fine puo' ancora arrivare
    uint8_t motors = 0; // motors allowed when this F command began / motori ammessi all'inizio di questo comando F
    static constexpr uint32_t staleMs = 50;  // discard an abandoned prefix / scarta un comando rimasto a meta'
    static constexpr uint32_t displayMs = 2; // the display is not urgent: avoids partial values / il display non e' urgente: evita valori parziali

    // EN: Late digits belong only to the current command. A device that was switched off
    //     must not resume the request, even if it is switched on again right after.
    // IT: Le cifre in ritardo valgono solo per il comando in corso. Un dispositivo che e' stato
    //     spento non deve riprendere la richiesta, anche se viene riacceso subito dopo.
    enum class Pulse : uint8_t { Ignored, Running, Resting };
    Pulse pulse = Pulse::Ignored;

    void cancel(char device) {
        motors &= ~(1u << (device - '0'));
    }
    bool allowed(char device) const {
        return motors & (1u << (device - '0'));
    }
    void finished(char device) {
        if(used && pulse == Pulse::Running && data[1] == device)
            pulse = Pulse::Resting;
    }
    // EN: Only a pulse that ended by itself can go on. The time of its end is kept,
    //     so the pause before the next pulse is never shortened.
    // IT: Prosegue solo un impulso finito da solo. L'istante della sua fine resta quello,
    //     cosi' la pausa prima dell'impulso successivo non si accorcia mai.
    bool extendPulse(unsigned count, unsigned &total, unsigned &index, bool &queued) {
        if(count <= total || pulse == Pulse::Ignored) return false;
        if(pulse == Pulse::Resting) {
            ++index;
            queued = true;
            pulse = Pulse::Running;
        }
        if(!queued) return false;
        total = count;
        return true;
    }

    static bool digit(int c) { return c >= '0' && c <= '9'; }
    static bool isX(int c) { return (c | 32) == 'x'; } // x or X, as before / x o X, come prima
    static bool opcode(int c) {
        return c == 'M' || c == 'F' || c == 'R' || c == 'S' ||
               c == 'E' || c == 'X' || c == DockStart;
    }
    static bool separator(int c) {
        return c <= 32 || c == ';' || c == ',' || c == '|';
    }
    // -1 invalid, 0 incomplete, 1 final, 2 valid, but its end may still arrive.
    // -1 non valido, 0 incompleto, 1 finito, 2 valido, ma la fine puo' ancora arrivare.
    int status(int next, uint32_t age) const {
        const char op = data[0];
        if(op == DockStart) return used == 1 ? 0 : (data[1] == DockEnd ? 1 : -1);
        if(op == 'S') return 1; // S0..S6 use the configured devices, as in OpenFIRE
        // Keep the legacy guard against stray E in text, also allow ES / ES6.
        if(op == 'E') return (separator(next) || next == 'S') ? 1 : -1;
        if(used < 2) return 0;
        const char id = data[1];
        if(op == 'X') {
            if(id != 'I' && id != 'R') return -1;
            return used == 2 ? 0 : (digit(data[2]) ? 1 : -1);
        }
        const bool hud = op == 'F' && id == 'D';
        if(!digit(id) && !hud && !(op == 'M' && id == 'D')) return -1;
        if(used < 3) return 0;
        if(hud ? (data[2] != 'A' && data[2] != 'L') : !isX(data[2])) return -1;
        if(used < 4) return 0;
        const char action = data[3];
        if(hud ? !isX(action) : !digit(action)) return -1;
        if(op == 'M') {
            const bool hasBar = id == 'D' && (action == '1' || action == '3');
            const char suffix = hasBar ? 'B' : (id == '0' && action == '1' ? 'L' : 0);
            if(!suffix || used == 5) return 1;
            if(next < 0) return 2;
            return next != suffix;
        }
        if(!hud && (id > '4' || action > '2')) return -1;
        if(op == 'F' && !hud && (action == '0' || (id < '2' && action == '1'))) return 1;
        if(!hud && used < 5) return 0;
        // EN: Raw game values such as F1x255 have a digit instead of the second x: skipped, as before.
        // IT: I valori grezzi dei giochi, come F1x255, hanno una cifra al posto della seconda x: si salta, come prima.
        const bool raw = op == 'F' && !hud && digit(data[4]);
        if(!hud && !raw && !isX(data[4])) return -1;
        if(!digits) return next < 0 || digit(next) ? 0 : -1;

        const bool count = op == 'F' && action == '2';
        if(count && value > 255 && !raw) return -1; // a raw value is not a count: see pulses / un valore grezzo non e' un conteggio: vedi pulses
        if(digit(next)) return (count || op == 'R') && digits == 3 ? -1 : 0;
        if(next < 0) {
            // EN: Never change a running effect with a partial time. The next command ends it too.
            // IT: Mai cambiare un effetto in corso con un tempo parziale. Lo chiude anche il comando successivo.
            if(op == 'R') return age >= staleMs ? 1 : 0;
            if(hud && age < displayMs) return 0;
            return 2;
        }
        return 1; // any other character ends the number, as before / ogni altro carattere chiude il numero, come prima
    }

    // Leave the next opcode in the stream. Never consume Desktop App data
    // following the binary dock handshake. Each call has a fixed byte budget.
    template<class Input>
    bool next(Input &input, int &budget, uint32_t now) {
        for(;;) {
            if(used) {
                const uint32_t age = now - last;
                const bool expired = age >= (data[0] == DockStart ? 1000u : staleMs);
                const int c = expired ? -1 : input.peek();
                // F0x2 followed by XI1 or XR2: that X starts a new command / quella X inizia un nuovo comando
                if(used == 5 && !digits && data[4] == 'X' && (c == 'I' || c == 'R')) data[0] = 'X', used = 1;
                const int state = status(c, age);
                // EN: A late digit made the count invalid: stop the pulses this command started.
                // IT: Una cifra in ritardo ha reso il numero non valido: ferma gli impulsi avviati da questo comando.
                if(state < 0 && pulse == Pulse::Running) {
                    data[3] = '0';
                    more = false;
                    return true;
                }
                if(state > 0 && pending) {
                    more = !expired && state == 2;
                    return true;
                }
                if(expired || state < 0 || state == 1) {
                    used = 0;
                    continue;
                }
                if(c < 0) return false;
                // The R in XR and a capital X used as separator (F0X1) are not new opcodes.
                if(opcode(c) && !(data[0] == 'X' ? used == 1 && c == 'R' : used >= 2 && c == 'X')) {
                    used = 0;
                    continue;
                }
            }
            if(!budget) return false;
            const int c = input.read();
            if(c < 0) return false;
            --budget;
            if(!used && !opcode(c)) continue;
            if(!used) {
                issued = false;
                digits = 0;
                value = 0;
                pulse = Pulse::Ignored;
                if(c == 'F') motors = FW_Common::gunMode == FW_Const::GunMode_Run ? 3u : 0u;
            }
            // EN: The number is built digit by digit and stops at 65535: games may send long raw values.
            // IT: Il numero si compone cifra per cifra e si ferma a 65535: i giochi possono mandare valori grezzi lunghi.
            if(used == sizeof(data) || (used == 4 && data[0] == 'F' && data[1] == 'D')) {
                const uint32_t n = uint32_t(value) * 10u + unsigned(c - '0');
                value = n > UINT16_MAX ? UINT16_MAX : n;
                if(digits < 3) ++digits;
            } else {
                data[used++] = char(c);
            }
            pending = true;
            last = now;
        }
    }
};

#ifdef USES_DISPLAY
// Only the serial parser owns these values. Publish the entire visible HUD
// in one naturally aligned 32-bit store. No shared flags or read-modify-write.
struct Hud {
    uint16_t life = 0, maximum = 0;
    uint8_t ammo = 0, type = 0;
    bool bar = false, mister = false, rescale = false;
    // 7 bits per visible counter, 2 for the layout, 4 independent flags.
    static constexpr unsigned valueBits = 7, lifeShift = valueBits, typeShift = lifeShift + valueBits;
    static constexpr uint32_t valueMask = (1u << valueBits) - 1;
    static constexpr uint32_t barBit = 1u << 16, activeBit = 1u << 17,
                              analogBit = 1u << 18, misterBit = 1u << 19;
    static constexpr uint32_t layoutMask = ~((1u << typeShift) - 1);
    static unsigned ammoOf(uint32_t w) { return w & valueMask; }
    static unsigned lifeOf(uint32_t w) { return (w >> lifeShift) & valueMask; }
    static unsigned typeOf(uint32_t w) { return (w >> typeShift) & 3; }
    void mode(unsigned next, bool percent) {
        // As in OpenFIRE, after MDx1B/MDx3B the next life value is the new 100%.
        type = next;
        bar = percent && (type == 1 || type == 3);
        rescale = bar;
        if(bar && life > maximum) maximum = life;
    }
    void reset() {
        const bool keep = mister;  // MiSTer mode stays on until restart, as in OpenFIRE / resta fino al riavvio, come in OpenFIRE
        *this = {};
        mister = keep;
    }
    void setLife(unsigned n) {
        life = n;
        if(rescale) maximum = 0, rescale = false;
        if(bar && life > maximum) maximum = life;
    }
    uint32_t pack(bool active, bool analog) const {
        // Hidden counters stay in the producer, without waking the display.
        const unsigned rounds = (type == 2 || type == 3) ? ammo : 0;
        const unsigned value = (type != 1 && type != 3) ? 0u : bar ? (maximum ? 100u * life / maximum : 0u)
                                   : (life > 10 ? 10u : life);
        return rounds | (value << lifeShift) | (uint32_t(type) << typeShift) |
               (bar ? barBit : 0u) | (active ? activeBit : 0u) |
               (analog ? analogBit : 0u) | (mister ? misterBit : 0u);
    }
};
#endif

// EN: M6, M8 and XI change the gun settings, but only for one game. The user's own values are kept here from
//     the first of these commands: E puts them back, and only they are saved to flash. Settings driven by a
//     physical switch are left to the switch.
// IT: M6, M8 e XI cambiano le impostazioni della pistola, ma solo per un gioco. I valori dell'utente si tengono
//     qui dal primo di questi comandi: E li rimette, e solo loro si salvano in flash. Le impostazioni comandate
//     da un interruttore fisico restano all'interruttore.
struct UserSettings {
    static constexpr unsigned count = 4;
    static constexpr int toggle[count] = {OF_Const::solenoid, OF_Const::rumble, OF_Const::autofire, OF_Const::rumbleFF};
    static constexpr int switches[count - 1] = {OF_Const::solenoidSwitch, OF_Const::rumbleSwitch, OF_Const::autofireSwitch};
    uint8_t user = 0; // one bit per setting / un bit per impostazione
    bool kept = false;

    static uint8_t now() {
        uint8_t bits = OF_FFB::burstFireActive << count | OF_FFB::autofireDoubleLengthWait << (count + 1);
        for(unsigned i = 0; i < count; ++i) bits |= OF_Prefs::toggles[toggle[i]] << i;
        return bits;
    }
    static void apply(uint8_t bits) {
        OF_FFB::burstFireActive = bits >> count & 1;
        OF_FFB::autofireDoubleLengthWait = bits >> (count + 1) & 1;
        for(unsigned i = 0; i < count; ++i)
            if(i == count - 1 || OF_Prefs::pins[switches[i]] < 0) OF_Prefs::toggles[toggle[i]] = bits >> i & 1;
    }
    void keep() { // before a command of the game / prima di un comando del gioco
        if(!kept) user = now(), kept = true;
    }
    void restore() {
        if(kept) apply(user), kept = false;
    }
};

MameReader reader;
UserSettings userSettings;
#ifdef USES_DISPLAY
static_assert(ExtDisplay::ScreenSerial_None == 0 && ExtDisplay::ScreenSerial_Life == 1 &&
              ExtDisplay::ScreenSerial_Ammo == 2 && ExtDisplay::ScreenSerial_Both == 3,
              "Keep the MDx0..3 wire codes in sync with ExtDisplay");
Hud hud;
std::atomic<uint32_t> publishedHud{0};
#endif
}

#ifdef USES_DISPLAY
void OF_Serial::ServiceDisplay(bool force)
{
    // One writer, one complete snapshot. Only the display task touches OLED.
    static uint32_t shown = 0;
    const uint32_t word = publishedHud.load(std::memory_order_relaxed);
    auto &oled = FW_Common::OLED;
    if(force && !(word & Hud::activeBit) && !Hud::typeOf(word)) {
        // Unchanged normal startup path. Allocate no HUD image until needed.
        oled.serialDisplayType = ExtDisplay::ScreenSerial_None;
        oled.lifeBar = false;
        oled.mister = word & Hud::misterBit;
        oled.ScreenModeChange(ExtDisplay::Screen_Normal, FW_Common::buttons.analogOutput);
        shown = word;
        return;
    }
    if(force || word != shown) {
        const uint32_t changed = word ^ shown;
        const bool redraw = force || (changed & Hud::layoutMask);
        const unsigned type = Hud::typeOf(word);
        const unsigned ammo = Hud::ammoOf(word);
        const unsigned life = Hud::lifeOf(word);
        oled.BeginHud();
        if(redraw) {
            oled.serialDisplayType = type;
            oled.lifeBar = word & Hud::barBit;
            oled.mister = word & Hud::misterBit;
            const auto screen = type == ExtDisplay::ScreenSerial_Both ? ExtDisplay::Screen_Mamehook_Dual :
                (type || (word & Hud::activeBit)) ? ExtDisplay::Screen_Mamehook_Single : ExtDisplay::Screen_Normal;
            oled.ScreenModeChange(screen, force ? FW_Common::buttons.analogOutput : bool(word & Hud::analogBit));
        }
        if((type == ExtDisplay::ScreenSerial_Ammo || type == ExtDisplay::ScreenSerial_Both) &&
           (redraw || Hud::ammoOf(changed)))
            oled.PrintAmmo(ammo, !redraw && ammo / 10 == Hud::ammoOf(shown) / 10);
        if((type == ExtDisplay::ScreenSerial_Life || type == ExtDisplay::ScreenSerial_Both) &&
           (redraw || Hud::lifeOf(changed)))
            oled.PrintLife(life);
        oled.EndHud();
        shown = word;
    }
    // A camera tick may have arrived while drawing in RAM.
    if(!FW_Common::irPosUpdateTick) oled.SendTile();
}
#endif

// Called while the input task is stopped. Keep HUD data and any partial
// display record, but never replay a pending motor command on resume.
void OF_Serial::SuspendFeedback()
{
    reader.motors = 0;
    serialQueue[SerialQueue_Solenoid] = serialQueue[SerialQueue_SolPulse] = false;
    serialQueue[SerialQueue_Rumble] = serialQueue[SerialQueue_RumbPulse] = false;
    #ifdef LED_ENABLE
    if(serialMode) serialLEDChange = true; // show the game's colour again on return / al ritorno rimette il colore del gioco
    #endif // LED_ENABLE
}

// A setting changed in the pause menu becomes the user's own value, even during a game.
// Un'impostazione cambiata nel menu di pausa diventa quella dell'utente, anche durante un gioco.
void OF_Serial::UserToggled(int setting)
{
    if(!userSettings.kept) return;
    for(unsigned i = 0; i < UserSettings::count; ++i)
        if(UserSettings::toggle[i] == setting)
            userSettings.user = (userSettings.user & ~(1u << i)) | OF_Prefs::toggles[setting] << i;
}

// Saves the user's own values, not those of the game in progress.
// Salva i valori dell'utente, non quelli del gioco in corso.
int OF_Serial::SaveUserToggles()
{
    if(!userSettings.kept) return OF_Prefs::SaveToggles();
    const uint8_t game = UserSettings::now();
    UserSettings::apply(userSettings.user);
    const int result = OF_Prefs::SaveToggles();
    UserSettings::apply(game);
    return result;
}

void OF_Serial::SerialProcessing()
{
    if(Serial.available() <= 0 && !(reader.used && reader.pending)) return; // nothing to do / niente da fare
    const uint32_t now = millis();
    int budget = 64;
    bool publish = false;
    while(reader.next(Serial, budget, now)) {
        const char *cmd = reader.data;
        const unsigned length = reader.used;
        using Pulse = MameReader::Pulse;
        const bool extension = reader.issued;
        const unsigned value = reader.value;
        reader.issued = true;
        reader.pending = false;
        if(!reader.more) reader.used = 0;
        switch(cmd[0]) {
        // Start Signal
        case 'S':
          if(serialMode)
              Serial.println("SERIALREAD: Detected Serial Start command while already in Serial handoff mode!");
          else {
              memset(serialQueue, 0, sizeof(serialQueue));
              #ifdef LED_ENABLE
              memset(ledTiming, 0, sizeof(ledTiming));
              #endif
              serialMode = true;
              publish = true;
              OF_FFB::FFBShutdown();

              #ifdef USES_SOLENOID
              serialSolCustomHoldLength = 0;
              serialSolCustomPauseLength = 0;
              #endif // USES_SOLENOID

              #ifdef USES_RUMBLE
              serialRumbCustomHoldLength = 0;
              serialRumbCustomPauseLength = 0;
              #endif // USES_RUMBLE

              #ifdef LED_ENABLE
                  // Set the LEDs to a mid-intense white.
                  OF_RGB::LedUpdate(127, 127, 127);
              #endif // LED_ENABLE

          }
          break;
        // Modesetting Signal
        case 'M':
          if(serialMode && (cmd[1] == '6' || cmd[1] == '8')) userSettings.keep();
          switch(cmd[1]) {
              // input mode
              case '0':
                if(cmd[3] > '2' && cmd[3] != '9') break;
                switch(cmd[3]) {
                    case '2': // "hybrid" - just use the default m&kb mode
                    case '0': // mouse & kb 
                      FW_Common::buttons.analogOutput = false;
                      Gamepad16.stickRight = false;   // the physical stick goes back on the left, as at startup and in the pause menus
                      break;
                    // gamepad
                    case '1':
                      FW_Common::buttons.analogOutput = true;
                      Gamepad16.stickRight = length == 5 && cmd[4] == 'L';
                      break;
                    // official "MiSTer optimized" mode
                    case '9':
                      FW_Common::buttons.analogOutput = true;
                      Gamepad16.stickRight = true;
                      // HACK SHACK - testing MiSTer-friendly default gamepad maps
                      LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportCode3 = PAD_A,
                      LightgunButtons::ButtonDesc[FW_Const::BtnIdx_A].reportCode3       = PAD_B,
                      LightgunButtons::ButtonDesc[FW_Const::BtnIdx_B].reportCode3       = PAD_X,
                      LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Reload].reportCode3  = PAD_Y,
                      LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Start].reportCode3   = PAD_START,
                      LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Select].reportCode3  = PAD_SELECT,
                      LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Up].reportCode3      = PAD_UP,
                      LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Down].reportCode3    = PAD_DOWN,
                      LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Left].reportCode3    = PAD_LEFT,
                      LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Right].reportCode3   = PAD_RIGHT,
                      LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Pedal].reportCode3   = PAD_LB,
                      LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Pedal2].reportCode3  = PAD_RB,
                      LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Pump].reportCode3    = PAD_C;
                      break;
                }
                if(!extension) FW_Common::buttons.ReleaseAll();
                #ifdef USES_DISPLAY
                    if(cmd[3] == '9') hud.mister = true;
                    publish = true;
                #endif
                break;
              // offscreen button mode
              case '1':
                switch(cmd[3]) {
                    // cursor in bottom left - just use disabled
                    case '1':
                    // "true offscreen shot" mode - just use disabled for now
                    case '3':
                    // disabled
                    case '0':
                      memcpy(&LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportType2,
                             &OF_Prefs::backupButtonDesc[FW_Const::BtnIdx_Trigger][2],
                             sizeof(LightgunButtons::Desc_s::reportType)*2);
                      // reset remapping for low button users if M1x2 was previously called
                      if(OF_Prefs::toggles[OF_Const::lowButtonsMode])
                          memcpy(&LightgunButtons::ButtonDesc[FW_Const::BtnIdx_A].reportType,
                                 OF_Prefs::backupButtonDesc[FW_Const::BtnIdx_A],
                                 sizeof(LightgunButtons::Desc_s::reportType)*2);
                      serialMappingsOffscreenShot = false;
                      break;
                    // offscreen button
                    case '2':
                      memcpy(&LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportType2,
                             OF_Prefs::backupButtonDesc[FW_Const::BtnIdx_A],
                             sizeof(LightgunButtons::Desc_s::reportType)*2);
                      // remap bindings for low button users to make e.g. VCop 3 playable with 1 btn + pedal
                      if(OF_Prefs::toggles[OF_Const::lowButtonsMode])
                          memcpy(&LightgunButtons::ButtonDesc[FW_Const::BtnIdx_A].reportType,
                                 OF_Prefs::backupButtonDesc[FW_Const::BtnIdx_Reload],
                                 sizeof(LightgunButtons::Desc_s::reportType)*2);
                      serialMappingsOffscreenShot = true;
                      break;
                }
                FW_Common::UpdateBindings(false);
                break;
              // pedal functionality
              case '2':
                switch(cmd[3]) {
                    // separate button (default to original binds)
                    case '0':
                      memcpy(&LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Pedal].reportType,
                             OF_Prefs::backupButtonDesc[FW_Const::BtnIdx_Pedal],
                             sizeof(OF_Prefs::backupButtonDesc[0]));
                      serialMappingsPedalMode = 0;
                      break;
                    // make reload button (mapping of Button A)
                    case '1':
                      memcpy(&LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Pedal].reportType,
                             OF_Prefs::backupButtonDesc[FW_Const::BtnIdx_A],
                             sizeof(OF_Prefs::backupButtonDesc[0]));
                      serialMappingsPedalMode = 1;
                      break;
                    // make middle mouse button (mapping of Button B, useful for low buttons mode & e.g. using VCop3 ES mode)
                    case '2':
                      memcpy(&LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Pedal].reportType,
                             OF_Prefs::backupButtonDesc[FW_Const::BtnIdx_B],
                             sizeof(OF_Prefs::backupButtonDesc[0]));
                      serialMappingsPedalMode = 2;
                      break;
                }
                FW_Common::UpdateBindings(false);
                break;
              // aspect ratio correction
              case '3':
                serialARcorrection = cmd[3] != '0';
                if(!serialMode) {
                    if(serialARcorrection) { Serial.println("Setting 4:3 correction on!"); }
                    else { Serial.println("Setting 4:3 correction off!"); }
                }
                break;
              #ifdef USES_TEMP
              // temp sensor disabling (why?)
              case '4':
                break;
              #endif // USES_TEMP
              // autoreload (TODO: maybe?)
              case '5':
                break;
              // rumble only mode (enable Rumble FF)
              case '6':
                switch(cmd[3]) {
                    // disable
                    case '0':
                      if(OF_Prefs::pins[OF_Const::solenoidSwitch] == -1 && OF_Prefs::pins[OF_Const::solenoidPin] >= 0)
                          OF_Prefs::toggles[OF_Const::solenoid] = true;
                      if(OF_Prefs::pins[OF_Const::rumblePin] >= 0) 
                          OF_Prefs::toggles[OF_Const::rumbleFF] = false;
                      break;
                    // enable
                    case '1':
                      if(OF_Prefs::pins[OF_Const::rumbleSwitch] == -1 && OF_Prefs::pins[OF_Const::rumblePin] >= 0) { OF_Prefs::toggles[OF_Const::rumble] = true; }
                      if(OF_Prefs::pins[OF_Const::solenoidSwitch] == -1 && OF_Prefs::pins[OF_Const::solenoidPin] >= 0) { OF_Prefs::toggles[OF_Const::solenoid] = false; }
                      if(OF_Prefs::pins[OF_Const::rumblePin] >= 0) { OF_Prefs::toggles[OF_Const::rumbleFF] = true; }
                      break;
                }
                // EN: Only for the local feedback. In a session SerialHandling() drives the solenoid: switching it off
                //     here would make it start again at once and restart its safety timer.
                // IT: Solo per gli effetti locali. Durante la sessione il solenoide e' gestito da SerialHandling(): spegnerlo
                //     qui lo farebbe ripartire subito e farebbe ripartire anche il suo timer di sicurezza.
                if(!serialMode) OF_FFB::FFBShutdown();
                break;
              #ifdef USES_SOLENOID
              // solenoid automatic mode
              case '8': {
                const bool burstWas = OF_FFB::burstFireActive, autofireWas = OF_Prefs::toggles[OF_Const::autofire];
                switch(cmd[3]) {
                // "auto"
                case '1':
                    OF_FFB::burstFireActive = true;
                    OF_Prefs::toggles[OF_Const::autofire] = false;
                    break;
                // "always on"
                case '2':
                    OF_Prefs::toggles[OF_Const::autofire] = true;
                    OF_FFB::burstFireActive = false;
                    break;
                // disabled
                case '0':
                    OF_Prefs::toggles[OF_Const::autofire] = false;
                    OF_FFB::burstFireActive = false;
                    break;
                }
                // Firing mode changed with the local feedback: end the shot in progress, or it could stay on.
                if(!serialMode && (OF_FFB::burstFireActive != burstWas || OF_Prefs::toggles[OF_Const::autofire] != autofireWas)) {
                    const bool held = OF_FFB::triggerHeld;
                    OF_FFB::FFBShutdown();
                    OF_FFB::triggerHeld = held;                    // Keep the trigger state, so holding it does not count as a new pull.
                }
                break; }
              #endif // USES_SOLENOID
              #ifdef USES_DISPLAY
              case 'D':
                if(cmd[3] <= '3') {
                    hud.mode(cmd[3] - '0', length == 5 && cmd[4] == 'B');
                    publish = true;
                }
                break;
              #endif // USES_DISPLAY
              default:
                if(!serialMode) Serial.println("SERIALREAD: Serial modesetting command found, but no valid set bit found!");
                break;
          }
          break;
        case 'E':
          #ifdef USES_DISPLAY
              hud.reset();
              publish = true;
          #endif
          if(!serialMode) {
              Serial.println("SERIALREAD: Detected Serial End command while Serial Handoff mode is already off!");
              break;
          }
          serialMode = false;
          userSettings.restore();
          memset(serialQueue, 0, sizeof(serialQueue));
          serialARcorrection = false;
          serialMappingsOffscreenShot = false;
          serialMappingsPedalMode = 0;
          #ifdef LED_ENABLE
              memset(ledTiming, 0, sizeof(ledTiming));
              serialLEDPulses = serialLEDPulsesLast = 0;
              serialLEDPulseRising = true;
              serialLEDR = serialLEDG = serialLEDB = 0;
              serialLEDChange = false;
              if(FW_Common::gunMode == FW_Const::GunMode_Run) OF_RGB::LedOff();
          #endif
          #ifdef USES_RUMBLE
              if(OF_Prefs::pins[OF_Const::rumblePin] >= 0) {
                  #ifdef ARDUINO_ARCH_ESP32
                  analogWrite(OF_Prefs::pins[OF_Const::rumblePin], 0);
                  #else
                  digitalWrite(OF_Prefs::pins[OF_Const::rumblePin], LOW);
                  #endif
              }
              serialRumbPulseStage = 0;
              serialRumbPulses = serialRumbPulsesLast = 0;
              serialRumbCustomHoldLength = serialRumbCustomPauseLength = 0;
          #endif
          #ifdef USES_SOLENOID
              OF_FFB::SetSolenoid(LOW);
              serialSolPulses = serialSolPulsesLast = 0;
              serialSolCustomHoldLength = serialSolCustomPauseLength = 0;
          #endif
          FW_Common::buttons.ReleaseAll();
          FW_Common::UpdateBindings(true);
          // Keep the exact acknowledgement used by existing hosts.
          Serial.println("Received end serial pulse, releasing FF override.");
          break;
        // OpenFIRE player and autofire mappings
        case 'X':
          switch(cmd[1]) {
              // Set Autofire Interval Length
              case 'I':
                if(serialMode) userSettings.keep();
                if(cmd[2] <= '1') OF_FFB::autofireDoubleLengthWait = cmd[2] == '1';
                break;
              // Remap player numbers
              case 'R':
              {
                char serialInput = cmd[2];
                if(serialInput >= '1' && serialInput <= '4') {
                    FW_Common::playerStartBtn = serialInput;
                    FW_Common::playerSelectBtn = serialInput + 4;
                    FW_Common::UpdateBindings(false);
                } else Serial.println("SERIALREAD: Player remap command called, but an invalid or no slot number was declared!");
                break;
              }
          }
          // End of 'X'
          break;
        case OF_Const::sDock1:
            if(!appSerialSessionActive) AppSerialEnterDockedMode(WebAppLink::SerialPort);
            break;

        case 'F': {
            const char device = cmd[1];
            #ifdef USES_DISPLAY
            if(device == 'D') {
                if(cmd[2] == 'A') hud.ammo = value > 99 ? 99 : value;
                else hud.setLife(value);
                publish = true;
                break;
            }
            #endif
            // Do not arm a future session or replay a pulse after leaving pause.
            if(!serialMode) break;
            const char action = cmd[3];
            if(device <= '1' && action != '0' && !reader.allowed(device)) break;
            const unsigned pulses = value > 255 ? 255 : (value ? value : 1);
            if(extension && action == '2') {
                if(FW_Common::gunMode != FW_Const::GunMode_Run) continue;
                #ifdef USES_SOLENOID
                if(device == '0')
                    reader.extendPulse(pulses, serialSolPulses, serialSolPulsesLast, serialQueue[SerialQueue_SolPulse]);
                #endif
                #ifdef USES_RUMBLE
                if(device == '1')
                    reader.extendPulse(pulses, serialRumbPulses, serialRumbPulsesLast, serialQueue[SerialQueue_RumbPulse]);
                #endif
                #ifdef LED_ENABLE
                if(device >= '2' && reader.extendPulse(pulses, serialLEDPulses, serialLEDPulsesLast, serialQueue[SerialQueue_LEDPulse])) {
                    serialLEDPulseChannel = device - '2';
                    serialLEDChange = true;
                }
                #endif
                continue;
            }
            switch(device) {
            #ifdef USES_SOLENOID
            case '0':
                if(action == '0') {
                    serialQueue[SerialQueue_Solenoid] = serialQueue[SerialQueue_SolPulse] = false;
                } else if(FW_Common::gunMode == FW_Const::GunMode_Run) {
                    if(action == '1') {
                        #ifdef USES_TEMP
                        // block every other signal if temp is at warning threshold
                        if(OF_Prefs::pins[OF_Const::tempPin] > -1) {
                            switch(OF_FFB::tempStatus) {
                            case OF_FFB::Temp_Safe:
                                serialQueue[SerialQueue_Solenoid] = true;
                                break;
                            case OF_FFB::Temp_Warning:
                                if(serialSolTempBuffer) serialQueue[SerialQueue_Solenoid] = true;
                                serialSolTempBuffer = !serialSolTempBuffer;
                                break;
                            case OF_FFB::Temp_Fatal:
                            default:
                                break;
                            }
                        } else
                        #endif // USES_TEMP
                        serialQueue[SerialQueue_Solenoid] = true;
                        // Switching from pulse to steady ON must not restart the
                        // safety timer or leave pulses queued after cut-off.
                        if(serialQueue[SerialQueue_Solenoid] && serialQueue[SerialQueue_SolPulse]) {
                            if(OF_FFB::GetSolenoid()) serialSolTimestamp = serialSolPulsesLastUpdate;
                            serialQueue[SerialQueue_SolPulse] = false;
                        }
                    } else if(!serialQueue[SerialQueue_SolPulse] && !serialQueue[SerialQueue_Solenoid]) {
                        serialSolPulses = pulses;
                        serialSolPulsesLast = 0;
                        serialQueue[SerialQueue_SolPulse] = true;
                        if(reader.more) reader.pulse = Pulse::Running;
                    }
                }
                break;
            #endif
            #ifdef USES_RUMBLE
            case '1':
                if(action == '0') {
                    serialQueue[SerialQueue_Rumble] = serialQueue[SerialQueue_RumbPulse] = false;
                } else if(FW_Common::gunMode == FW_Const::GunMode_Run) {
                    if(action == '1') {
                        serialQueue[SerialQueue_Rumble] = true;
                        serialQueue[SerialQueue_RumbPulse] = false;
                    } else if(!serialQueue[SerialQueue_RumbPulse] && !serialQueue[SerialQueue_Rumble]) {
                        serialRumbPulses = pulses;
                        serialRumbPulsesLast = 0;
                        serialQueue[SerialQueue_RumbPulse] = true;
                        if(reader.more) reader.pulse = Pulse::Running;
                    }
                }
                break;
            #endif
            #ifdef LED_ENABLE
            case '2': case '3': case '4': {
                const unsigned ch = device - '2';
                if(action == '2') {
                    if(serialQueue[SerialQueue_LEDPulse]) break;
                    serialQueue[SerialQueue_LEDPulse] = true;
                    serialLEDPulseChannel = ch;
                    serialLEDPulses = pulses;
                    serialLEDPulsesLast = 0;
                    if(reader.more) reader.pulse = Pulse::Running;
                } else {
                    if(serialQueue[SerialQueue_LEDPulse])
                        serialLEDR = serialLEDG = serialLEDB = 0;
                    serialQueue[SerialQueue_LEDPulse] = false;
                    uint8_t &level = ch == 0 ? serialLEDR : (ch == 1 ? serialLEDG : serialLEDB);
                    level = action == '0' ? 0 : (value > 255 ? 255 : value);
                }
                serialLEDChange = true;
                break;
            }
            #endif
            }
            break;
        }
        case 'R':
            // R*x2 (analogue override) remains reserved.
            if(cmd[3] == '2') break;
            switch(cmd[1]) {
            #ifdef USES_SOLENOID
            case '0':
                (cmd[3] == '0' ? serialSolCustomHoldLength : serialSolCustomPauseLength) = value;
                break;
            #endif
            #ifdef USES_RUMBLE
            case '1':
                (cmd[3] == '0' ? serialRumbCustomHoldLength : serialRumbCustomPauseLength) = value;
                break;
            #endif
            #ifdef LED_ENABLE
            case '2': case '3': case '4':
                ledTiming[cmd[1] - '2'][cmd[3] - '0'] = value;
                break;
            #endif
            }
            break;
        }

        // Coalesce consecutive HUD/colour records, but let SerialHandling see
        // every actuator transition before consuming another one.
        if(cmd[0] == 'F' && (cmd[1] == 'D' || (cmd[1] >= '2' && cmd[3] != '2'))) continue;
        if(cmd[0] == 'R' || (cmd[0] == 'M' && cmd[1] == 'D')) continue;
        break;
    }
    #ifdef USES_DISPLAY
    if(publish) publishedHud.store(hud.pack(serialMode, FW_Common::buttons.analogOutput),
                                  std::memory_order_relaxed);
    #else
    (void)publish;
    #endif
}


void OF_Serial::SerialHandling()
{
    // The Mamehook feedback system handles most of the timing for us.
    // For the most part, all we have to do is just read and process what it sends us at face value.
    // Solenoid "normal" enable bits need to be monitored to ensure it isn't on for too long, and force shutdown if it is.
    // Solenoid "pulse" bits will borrow from current force feedback settings.
    // Rumble pulse bits are also something we do need to calculate ourselves.
    // The display is serviced separately by the camera task.

    #ifdef USES_SOLENOID
      if(OF_Prefs::toggles[OF_Const::solenoid]) {
          #ifdef USES_TEMP
          if(OF_Prefs::pins[OF_Const::tempPin] >= 0 && OF_FFB::tempStatus == OF_FFB::Temp_Fatal) {
              reader.cancel('0');
              serialQueue[SerialQueue_Solenoid] = serialQueue[SerialQueue_SolPulse] = false;
          }
          #endif // USES_TEMP
          // Solenoid "on" command
          if(serialQueue[SerialQueue_Solenoid]) {
              if(OF_FFB::GetSolenoid()) {
                  if(millis() - serialSolTimestamp > SERIAL_SOLENOID_MAXSHUTOFF) {
                      OF_FFB::SetSolenoid(LOW);
                      serialQueue[SerialQueue_Solenoid] = false;
                  }
              } else {
                  OF_FFB::SetSolenoid(HIGH);
                  serialSolTimestamp = millis();
              }
          // Solenoid "pulse" command
          } else if(serialQueue[SerialQueue_SolPulse]) {
              if(!serialSolPulsesLast) {                            // Have we started pulsing?
                  OF_FFB::SetSolenoid(HIGH);  // Start pulsing it on!
                  serialSolPulsesLast++;                                 // Start the sequence.
                  serialSolPulsesLastUpdate = millis();                  // timestamp
              } else if(serialSolPulsesLast <= serialSolPulses) {   // Have we met the pulses quota?
                  if(OF_FFB::GetSolenoid()) {
                      const uint32_t hold = serialSolCustomHoldLength ? serialSolCustomHoldLength :
                          OF_Prefs::settings[OF_Const::solenoidOnLength];
                      if(millis() - serialSolPulsesLastUpdate >= hold) {
                          OF_FFB::SetSolenoid(LOW);
                          serialSolPulsesLastUpdate = millis();
                          if(serialSolPulsesLast >= serialSolPulses) {
                              serialQueue[SerialQueue_SolPulse] = false;
                              reader.finished('0');
                          } else ++serialSolPulsesLast;
                      }
                  } else {
                      const uint32_t pause = serialSolCustomPauseLength ? serialSolCustomPauseLength :
                          (OF_Prefs::settings[OF_Const::solenoidOffLength] << (OF_FFB::autofireDoubleLengthWait ? 1 : 0));
                      if(millis() - serialSolPulsesLastUpdate >= pause) {
                          OF_FFB::SetSolenoid(HIGH);
                          serialSolPulsesLastUpdate = millis();
                      }
                  }
              }
          } else OF_FFB::SetSolenoid(LOW);
      // solenoid toggle not allowed, just force it off.
      } else {
          reader.cancel('0');
          serialQueue[SerialQueue_Solenoid] = false, serialQueue[SerialQueue_SolPulse] = false;  // Cancel the requests, so they do not resume by themselves when the switch is turned back on.
          OF_FFB::SetSolenoid(LOW);
      }
  #endif // USES_SOLENOID

  #ifdef USES_RUMBLE
      if(OF_Prefs::pins[OF_Const::rumblePin] < 0) {
          reader.cancel('1');
          serialQueue[SerialQueue_Rumble] = serialQueue[SerialQueue_RumbPulse] = false;
      } else if(OF_Prefs::toggles[OF_Const::rumble]) {
          // Rumble "on" command
          if(serialQueue[SerialQueue_Rumble]) {
              analogWrite(OF_Prefs::pins[OF_Const::rumblePin], OF_Prefs::settings[OF_Const::rumbleStrength]); // turn/keep it on.
          // Rumble "pulse" command
          } else if(serialQueue[SerialQueue_RumbPulse]) {
              // Pulses start
              if(!serialRumbPulsesLast) {
                  if(serialRumbCustomHoldLength && serialRumbCustomPauseLength)
                       analogWrite(OF_Prefs::pins[OF_Const::rumblePin], OF_Prefs::settings[OF_Const::rumbleStrength]);
                  else analogWrite(OF_Prefs::pins[OF_Const::rumblePin], OF_Prefs::settings[OF_Const::rumbleStrength] / 3);
                  serialRumbPulseStage = 0;                              // Set that we're at stage 0.
                  serialRumbPulsesLast++;
                  serialRumbPulsesLastUpdate = millis();
              // Pulses processing
              } else if(serialRumbPulsesLast <= serialRumbPulses) {
                  // G4IR-style on/off style ramping
                  if(serialRumbCustomHoldLength && serialRumbCustomPauseLength) {
                      if(!serialRumbPulseStage) {
                          if(millis() - serialRumbPulsesLastUpdate > serialRumbCustomHoldLength) {
                              serialRumbPulseStage = 1;
                              #ifdef ARDUINO_ARCH_ESP32
                                analogWrite(OF_Prefs::pins[OF_Const::rumblePin], 0); // [ESP32_PORT] per ESP32
                              #else //rp2040
                              digitalWrite(OF_Prefs::pins[OF_Const::rumblePin], LOW);
                              #endif
                              serialRumbPulsesLastUpdate = millis();
                              if(serialRumbPulsesLast >= serialRumbPulses) {
                                  serialQueue[SerialQueue_RumbPulse] = false;
                                  reader.finished('1');
                              } else ++serialRumbPulsesLast;
                          }
                      } else if(millis() - serialRumbPulsesLastUpdate > serialRumbCustomPauseLength) {
                          serialRumbPulseStage = 0;
                          analogWrite(OF_Prefs::pins[OF_Const::rumblePin], OF_Prefs::settings[OF_Const::rumbleStrength]);
                          serialRumbPulsesLastUpdate = millis();          // Timestamp our last pulse event.
                      }
                  // OF-style analog ramping
                  } else if(millis() - serialRumbPulsesLastUpdate > serialRumbPulsesLength) { // have we waited enough time between pulse stages?
                      switch(serialRumbPulseStage) {
                          // Rising to Sustain
                          case 0:
                              analogWrite(OF_Prefs::pins[OF_Const::rumblePin], OF_Prefs::settings[OF_Const::rumbleStrength]);
                              serialRumbPulseStage++;                    // Increments the stage of the pulse.
                              serialRumbPulsesLastUpdate = millis();     // and timestamps when we've had updated this last.
                              break;                                     // Then quits until next pulse stage
                          // Sustain to Falling
                          case 1:
                              analogWrite(OF_Prefs::pins[OF_Const::rumblePin], OF_Prefs::settings[OF_Const::rumbleStrength] / 2);
                              serialRumbPulseStage++;
                              serialRumbPulsesLastUpdate = millis();
                              break;
                          // Falloff
                          case 2:
                              analogWrite(OF_Prefs::pins[OF_Const::rumblePin], OF_Prefs::settings[OF_Const::rumbleStrength] / 3);
                              serialRumbPulseStage++;
                              serialRumbPulsesLastUpdate = millis();
                              break;
                          // Check
                          case 3:
                              if(serialRumbPulsesLast >= serialRumbPulses) {
                                  #ifdef ARDUINO_ARCH_ESP32
                                    analogWrite(OF_Prefs::pins[OF_Const::rumblePin], 0); // [ESP32_PORT] per ESP32
                                  #else //rp2040
                                  digitalWrite(OF_Prefs::pins[OF_Const::rumblePin], LOW);
                                  #endif
                                  serialQueue[SerialQueue_RumbPulse] = false;
                              } else serialRumbPulsesLast++, serialRumbPulseStage = 0;
                              break;
                      }
                  }
              }
          // Rumble "off"
          } else 
                #ifdef ARDUINO_ARCH_ESP32
                    analogWrite(OF_Prefs::pins[OF_Const::rumblePin], 0); // [ESP32_PORT] per ESP32
                #else //rp2040
                    digitalWrite(OF_Prefs::pins[OF_Const::rumblePin], LOW);
                #endif        
      // Rumble disabled, not allowed to be on
      } else {
                reader.cancel('1');
                serialQueue[SerialQueue_Rumble] = false, serialQueue[SerialQueue_RumbPulse] = false;  // Cancel the requests, so they do not resume by themselves when the switch is turned back on.
                #ifdef ARDUINO_ARCH_ESP32
                    analogWrite(OF_Prefs::pins[OF_Const::rumblePin], 0); // [ESP32_PORT] per ESP32
                #else //rp2040
                    digitalWrite(OF_Prefs::pins[OF_Const::rumblePin], LOW);
                #endif  
      }
  #endif // USES_RUMBLE

    #ifdef LED_ENABLE
    if(serialLEDChange) {
        if(serialQueue[SerialQueue_LEDPulse]) {
            const unsigned ch = serialLEDPulseChannel;
            uint8_t &level = ch == 0 ? serialLEDR : (ch == 1 ? serialLEDG : serialLEDB);
            const auto &timing = ledTiming[ch];
            const bool custom = timing[0] || timing[1];
            const uint32_t now = millis();
            if(!serialLEDPulsesLast) {
                serialLEDR = serialLEDG = serialLEDB = 0;
                serialLEDPulsesLast = 1;
                serialLEDPulseRising = !custom;
                serialLEDPulsesLastUpdate = now;
                // Emit the first step now, before another colour can replace it.
                level = custom ? 255 : 3;
                OF_RGB::LedUpdate(serialLEDR, serialLEDG, serialLEDB);
            } else {
                const uint16_t interval = timing[serialLEDPulseRising ? 1 : 0];
                if(now - serialLEDPulsesLastUpdate >= (interval ? interval : serialLEDPulsesLength + 1)) {
                    serialLEDPulsesLastUpdate = now;
                    if(custom) level = serialLEDPulseRising ? 255 : 0;
                    else level += serialLEDPulseRising ? 3 : -3;
                    if(level == 255) serialLEDPulseRising = false;
                    if(!level) {
                        serialLEDPulseRising = true;
                        if(serialLEDPulsesLast >= serialLEDPulses) {
                            serialQueue[SerialQueue_LEDPulse] = false;
                            serialLEDChange = false;
                            reader.finished(char('2' + ch));
                        } else ++serialLEDPulsesLast;
                    }
                    OF_RGB::LedUpdate(serialLEDR, serialLEDG, serialLEDB);
                }
            }
        } else {
            if(serialLEDR || serialLEDG || serialLEDB) OF_RGB::LedUpdate(serialLEDR, serialLEDG, serialLEDB);
            else OF_RGB::LedOff();
            serialLEDChange = false;
        }
    }
    #endif // LED_ENABLE
}
#endif // MAMEHOOKER

// ==================== FINE CODICE PER MAMEHOOKER =======================================

// ===== Desktop App framed serial protocol ===================================

// Pin map that was active before an App commit started. It is needed because
// OF_Prefs::pins is overwritten by incoming records before PinsReset() runs.
static int8_t appSerialPinsBeforeCommit[OF_Const::boardInputsCount] = {};
static bool appSerialPinsBeforeCommitValid = false;

uint8_t OF_Serial::AppSerialCRC8(const uint8_t *data, uint16_t length)
{
    uint8_t crc = 0;

    while(length--) {
        crc ^= *data++;
        for(uint8_t bit = 0; bit < 8; ++bit)
            crc = (crc & 0x80) ? (uint8_t)((crc << 1) ^ 0x9B) : (uint8_t)(crc << 1);
    }

    return crc;
}

uint8_t OF_Serial::AppSerialNextSequence()
{
    ++appSerialTxSequence;
    if(appSerialTxSequence == 0)
        appSerialTxSequence = 1;

    return appSerialTxSequence;
}

void OF_Serial::AppSerialSessionBegin()
{
    #ifdef MAMEHOOKER
    userSettings.restore(); // the App reads and edits the user's own values / l'App legge e modifica i valori dell'utente
    #endif // MAMEHOOKER
    appSerialSessionActive = true;
    appSerialRxLength = 0;
    appSerialRxTimestamp = 0;
    appSerialTxSequence = 0;
    appSerialRawDockState[0] = appSerialRawDockState[1] = 0;
    appSerialLastRxValid = false;
    appSerialCommitActive = false;
    appSerialCommitFailed = false;
    appSerialCalibrationCancel = false;
    // A new serial session must not discard RAM awaiting a successful save.
    FW_Common::dockedSaving = appSerialPinsBeforeCommitValid;

    appSerialWaitingForAck = false;
    appSerialDispatching = false;
    appSerialProcessingDeferred = false;
    appSerialDeferredValid = false;

    appSerialRxClean = true;
    appSerialRedockRequested = false;
    appSerialSessionConfirmed = false;
    ++appSerialSessionCounter;
}

void OF_Serial::AppSerialSessionEnd()
{
    appSerialSessionActive = false;
    appSerialRxLength = 0;
    appSerialRxTimestamp = 0;
    appSerialRawDockState[0] = appSerialRawDockState[1] = 0;
    appSerialLastRxValid = false;
    appSerialCommitActive = false;
    appSerialCommitFailed = false;
    appSerialCalibrationCancel = false;
    FW_Common::dockedSaving = appSerialPinsBeforeCommitValid;

    appSerialWaitingForAck = false;
    appSerialDeferredValid = false;

    appSerialRxClean = true;
    appSerialRedockRequested = false;
}

void OF_Serial::AppSerialEnterDockedMode(WebAppLink link)
{
    WebAppSerial::Use(link);
    AppSerialSessionBegin();

    #if /*defined(ARDUINO_ARCH_RP2040) &&*/ defined(DUAL_CORE) // This may be being run from Core 1, so signal if running in main Run Mode.
    if(FW_Common::gunMode == FW_Const::GunMode_Run) {
        #ifdef ARDUINO_ARCH_ESP32
        esp32_fifo.push(FW_Const::GunMode_Docked);
        esp32_fifo.pop();
        #else //rp2040
        rp2040.fifo.push(FW_Const::GunMode_Docked);
        rp2040.fifo.pop();
        #endif
    }
    else FW_Common::SetMode(FW_Const::GunMode_Docked);
    #else
    FW_Common::SetMode(FW_Const::GunMode_Docked);
    #endif // DUAL_CORE
}

void OF_Serial::AppSerialAbandonSession()
{
    appSerialRedockRequested = false;

    if(!appSerialSessionActive)
        return;

    if(FW_Common::gunMode == FW_Const::GunMode_Calibration ||
       FW_Common::gunMode == FW_Const::GunMode_Verification) {
        // Same as a full disconnect received during calibration: ExecCalMode()
        // consumes the cancel request and restores the backed-up profile, then
        // the sCaliProfile dispatch ends the session and restores Run mode.
        appSerialCalibrationCancel = true;
        appSerialSessionActive = false;
        return;
    }

    appSerialCommitActive = false;
    appSerialCommitFailed = false;
    AppSerialSessionEnd();

    // With a partly transferred configuration stay Docked (as after FE FE FE):
    // the next App session is told to save again.
    if(!appSerialPinsBeforeCommitValid)
        AppSerialRestoreRunState();
}

void OF_Serial::AppSerialEndUnansweredSession()
{
    if(appSerialSessionActive && !appSerialSessionConfirmed)
        AppSerialAbandonSession();
}

bool OF_Serial::AppSerialTakeLinkLost()
{
    // Always consumed: a page closing while the App uses the serial link is irrelevant.
    const bool lost = WebApp_TakeClientLost();
    return lost && appSerialSessionActive && WebAppSerial::IsWebSocket();
}

bool OF_Serial::AppSerialWebDockPending()
{
    return WebAppSerial::Ops(WebAppLink::WebSocket).available() > 0 || WebApp_ClientLostPending();
}

bool OF_Serial::AppSerialInputPending()
{
    if(WebAppSerial::available() > 0)
        return true;
    if(WebAppSerial::Ops(WebAppLink::SerialPort).available() > 0)
        return true;
    return OF_WebConfigModeActive && AppSerialWebDockPending();
}

bool OF_Serial::AppSerialPollDock(WebAppLink link)
{
    if(link == WebAppLink::WebSocket && !OF_WebConfigModeActive)
        return false;

    const OF_WebSerialWrapper::SerialOps &stream = WebAppSerial::Ops(link);
    const uint8_t index = link == WebAppLink::WebSocket ? 1 : 0;

    if(appSerialSessionActive) {
        // One App at a time: discard what arrives on the other link (its dock
        // retries must not start a stale session when this one ends).
        if(link != WebAppSerial::link) {
            while(stream.available() > 0 && stream.read() >= 0) {}
            appSerialRawDockState[index] = 0;
        }
        return false;
    }

    if(appSerialRawDockState[index] != 0 &&
       millis() - appSerialRawDockTimestamp[index] > APP_SERIAL_FRAME_TIMEOUT)
        appSerialRawDockState[index] = 0;

    while(stream.available() > 0) {
        const int incoming = stream.read();
        if(incoming < 0)
            return false;

        if(appSerialRawDockState[index] != 0 && incoming == OF_Const::sDock2) {
            appSerialRawDockState[index] = 0;
            AppSerialEnterDockedMode(link);
            return true;
        }

        appSerialRawDockState[index] = incoming == OF_Const::sDock1 ? 1 : 0;
        if(appSerialRawDockState[index] != 0)
            appSerialRawDockTimestamp[index] = millis();
    }
    return false;
}

void OF_Serial::SerialProcessingWebDock()
{
    // A page that disconnected while no App was docked has no session to end.
    if(!appSerialSessionActive)
        WebApp_TakeClientLost();

    AppSerialPollDock(WebAppLink::WebSocket);
}

bool OF_Serial::AppSerialWriteFrame(uint8_t typeFlags, uint8_t command, uint8_t sequence, const void *payload, uint8_t length)
{
    if(length > APP_SERIAL_MAX_PAYLOAD || (length > 0 && payload == nullptr))
        return false;

    appSerialTxBuffer[0] = APP_SERIAL_START_1;
    appSerialTxBuffer[1] = APP_SERIAL_START_2;
    appSerialTxBuffer[2] = typeFlags;
    appSerialTxBuffer[3] = command;
    appSerialTxBuffer[4] = sequence;
    appSerialTxBuffer[5] = length;

    if(length > 0)
        memcpy(&appSerialTxBuffer[6], payload, length);

    appSerialTxBuffer[6 + length] = AppSerialCRC8(&appSerialTxBuffer[2], (uint16_t)(4 + length));
    const uint16_t frameLength = (uint16_t)(APP_SERIAL_OVERHEAD + length);

    const bool written = WebAppSerial::write(appSerialTxBuffer, frameLength) == frameLength;

    // Reliable frames are followed immediately by a wait for the peer's ACK.
    // Push them out now instead of relying on the USB/serial buffer latency.
    // Best-effort real-time events deliberately remain non-blocking.
    if(written && (typeFlags & APP_SERIAL_TYPE_MASK) != APP_SERIAL_TYPE_EVENT)
        WebAppSerial::flush();

    return written;
}

void OF_Serial::AppSerialSendAck(uint8_t command, uint8_t sequence)
{
    AppSerialWriteFrame(APP_SERIAL_TYPE_ACK, command, sequence, nullptr, 0);
}

bool OF_Serial::AppSerialReadFrame(AppSerialFrame_s &frame)
{
    if(appSerialRxLength > 0 && millis() - appSerialRxTimestamp > APP_SERIAL_FRAME_TIMEOUT) {
        appSerialRxLength = 0;
        appSerialRxClean = true;
    }

    for(;;) {
        while(appSerialRxLength >= 2) {
            uint16_t start = 0;
            while(start + 1 < appSerialRxLength &&
                  (appSerialRxBuffer[start] != APP_SERIAL_START_1 || appSerialRxBuffer[start + 1] != APP_SERIAL_START_2))
                ++start;

            if(start + 1 >= appSerialRxLength) {
                // A new App docking on this link while the previous session is
                // still active (page reload, App restarted): the raw handshake
                // must start exactly on a clean frame boundary, and the current
                // App must already have answered (else it is its own dock retry).
                if(appSerialSessionActive && appSerialSessionConfirmed &&
                   appSerialRxClean && appSerialRxLength == 2 &&
                   appSerialRxBuffer[0] == OF_Const::sDock1 &&
                   appSerialRxBuffer[1] == OF_Const::sDock2) {
                    appSerialRxLength = 0;
                    appSerialRedockRequested = true;
                    return false;
                }

                if(appSerialRxBuffer[appSerialRxLength - 1] == APP_SERIAL_START_1) {
                    appSerialRxBuffer[0] = APP_SERIAL_START_1;
                    appSerialRxLength = 1;
                } else appSerialRxLength = 0;
                appSerialRxClean = false;
                break;
            }

            if(start > 0) {
                memmove(appSerialRxBuffer, &appSerialRxBuffer[start], appSerialRxLength - start);
                appSerialRxLength -= start;
                appSerialRxClean = false;
            }

            if(appSerialRxLength < 6)
                break;

            const uint8_t typeFlags = appSerialRxBuffer[2];
            const uint8_t type = typeFlags & APP_SERIAL_TYPE_MASK;
            const uint8_t sequence = appSerialRxBuffer[4];
            const uint8_t length = appSerialRxBuffer[5];
            const bool invalidFlags = (typeFlags & (uint8_t)~(APP_SERIAL_TYPE_MASK | APP_SERIAL_FLAG_FINAL)) != 0;
            const bool invalidFinal = (typeFlags & APP_SERIAL_FLAG_FINAL) &&
                                      (type != APP_SERIAL_TYPE_RESPONSE || length != 0);
            const bool invalidSequence = (type == APP_SERIAL_TYPE_EVENT) ? (sequence != 0) : (sequence == 0);
            const bool invalidAck = type == APP_SERIAL_TYPE_ACK && length != 0;

            if(invalidFlags || invalidFinal || invalidSequence || invalidAck || length > APP_SERIAL_MAX_PAYLOAD) {
                memmove(appSerialRxBuffer, &appSerialRxBuffer[1], --appSerialRxLength);
                appSerialRxClean = false;
                continue;
            }

            const uint16_t frameLength = (uint16_t)(APP_SERIAL_OVERHEAD + length);
            if(appSerialRxLength < frameLength)
                break;

            const uint8_t receivedCRC = appSerialRxBuffer[6 + length];
            const uint8_t calculatedCRC = AppSerialCRC8(&appSerialRxBuffer[2], (uint16_t)(4 + length));
            if(receivedCRC != calculatedCRC) {
                memmove(appSerialRxBuffer, &appSerialRxBuffer[1], --appSerialRxLength);
                appSerialRxClean = false;
                continue;
            }

            frame.typeFlags = typeFlags;
            frame.command = appSerialRxBuffer[3];
            frame.sequence = sequence;
            frame.length = length;
            frame.crc = receivedCRC;
            if(length > 0)
                memcpy(frame.payload, &appSerialRxBuffer[6], length);

            appSerialRxLength -= frameLength;
            if(appSerialRxLength > 0)
                memmove(appSerialRxBuffer, &appSerialRxBuffer[frameLength], appSerialRxLength);

            appSerialRxClean = true;
            if(appSerialSessionActive)
                appSerialSessionConfirmed = true;
            return true;
        }

        if(!WebAppSerial::available())
            return false;

        const int incoming = WebAppSerial::read();
        if(incoming < 0)
            return false;

        if(appSerialRxLength >= APP_SERIAL_MAX_FRAME) {
            memmove(appSerialRxBuffer, &appSerialRxBuffer[1], APP_SERIAL_MAX_FRAME - 1);
            appSerialRxLength = APP_SERIAL_MAX_FRAME - 1;
            appSerialRxClean = false;
        }

        appSerialRxBuffer[appSerialRxLength++] = (uint8_t)incoming;
        appSerialRxTimestamp = millis();
    }
}

bool OF_Serial::AppSerialRequestMatchesLast(const AppSerialFrame_s &frame)
{
    return appSerialLastRxValid &&
           appSerialLastRxCommand == frame.command &&
           appSerialLastRxSequence == frame.sequence &&
           appSerialLastRxLength == frame.length &&
           appSerialLastRxCRC == frame.crc;
}

void OF_Serial::AppSerialProcessDeferredRequest()
{
    if(appSerialWaitingForAck ||
       appSerialDispatching ||
       appSerialProcessingDeferred)
        return;

    appSerialProcessingDeferred = true;

    while(appSerialSessionActive &&
          appSerialDeferredValid &&
          !appSerialWaitingForAck) {
        const AppSerialFrame_s frame = appSerialDeferredFrame;
        appSerialDeferredValid = false;
        AppSerialHandleFrame(frame);
    }

    appSerialProcessingDeferred = false;
}

void OF_Serial::AppSerialHandleFrame(const AppSerialFrame_s &frame)
{
    const uint8_t type = frame.typeFlags & APP_SERIAL_TYPE_MASK;

    if(type != APP_SERIAL_TYPE_REQUEST)
        return;

    const bool duplicate = AppSerialRequestMatchesLast(frame);

    if(!duplicate) {
        appSerialLastRxValid = true;
        appSerialLastRxCommand = frame.command;
        appSerialLastRxSequence = frame.sequence;
        appSerialLastRxLength = frame.length;
        appSerialLastRxCRC = frame.crc;
    }

    // The complete request frame has been received and validated.
    AppSerialSendAck(frame.command, frame.sequence);

    if(!duplicate) {
        const bool alreadyDispatching = appSerialDispatching;
        appSerialDispatching = true;
        AppSerialDispatchRequest(frame);
        appSerialDispatching = alreadyDispatching;
    }

    AppSerialProcessDeferredRequest();
}

bool OF_Serial::AppSerialSendReliable(uint8_t typeFlags,
                                      uint8_t command,
                                      const void *payload,
                                      uint8_t length,
                                      uint8_t sequence)
{
    if(!appSerialSessionActive || length > APP_SERIAL_MAX_PAYLOAD)
        return false;

    // Single-result commit replies echo the request sequence. Other response
    // streams retain their independent per-frame sequence, as before.
    if(sequence == 0)
        sequence = AppSerialNextSequence();

    bool success = false;

    appSerialWaitingForAck = true;

    for(uint8_t attempt = 0;
        attempt <= APP_SERIAL_MAX_RETRIES &&
        appSerialSessionActive &&
        !success;
        ++attempt) {
        if(!AppSerialWriteFrame(typeFlags,
                                command,
                                sequence,
                                payload,
                                length))
            break;

        const unsigned long started = millis();

        while(appSerialSessionActive &&
              millis() - started < APP_SERIAL_ACK_TIMEOUT &&
              !success) {
            AppSerialFrame_s frame;

            while(AppSerialReadFrame(frame)) {
                const uint8_t type =
                    frame.typeFlags & APP_SERIAL_TYPE_MASK;

                if(type == APP_SERIAL_TYPE_ACK) {
                    if(frame.command == command &&
                       frame.sequence == sequence) {
                        success = true;
                        break;
                    }

                    continue;
                }

                if(type == APP_SERIAL_TYPE_REQUEST) {
                    if(AppSerialRequestMatchesLast(frame)) {
                        // The App is retrying the request whose response is
                        // currently waiting for confirmation.
                        AppSerialSendAck(frame.command, frame.sequence);
                    } else {
                        // A following valid request proves that the stop-and-
                        // wait peer has advanced beyond this response. Retain
                        // the request, complete this send and dispatch it after
                        // unwinding the current command.
                        if(!appSerialDeferredValid) {
                            appSerialDeferredFrame = frame;
                            appSerialDeferredValid = true;
                        }

                        success = true;
                        break;
                    }
                }
            }

            // The App that owned this session is gone: stop waiting for its ACK.
            if(!success && (appSerialRedockRequested || AppSerialTakeLinkLost())) {
                AppSerialAbandonSession();
                break;
            }

            if(!success)
                yield();
        }
    }

    appSerialWaitingForAck = false;

    if(!appSerialDispatching)
        AppSerialProcessDeferredRequest();

    return success;
}

bool OF_Serial::AppSerialSendResponse(uint8_t command,
                                      const void *payload,
                                      uint8_t length,
                                      bool final)
{
    if(final && length != 0)
        return false;

    const uint8_t typeFlags =
        APP_SERIAL_TYPE_RESPONSE |
        (final ? APP_SERIAL_FLAG_FINAL : 0);

    return AppSerialSendReliable(typeFlags, command, payload, length);
}

bool OF_Serial::AppSerialSendEvent(uint8_t command, const void *payload, uint8_t length)
{
    if(!appSerialSessionActive)
        return false;

    return AppSerialWriteFrame(APP_SERIAL_TYPE_EVENT, command, 0, payload, length);
}

void OF_Serial::AppSerialSendError(uint8_t error)
{
    if(error)
        AppSerialSendResponse(OF_Const::sError, &error, 1);
    else AppSerialSendResponse(OF_Const::sError);
}

void OF_Serial::AppSerialSendCommitError(const AppSerialFrame_s &frame)
{
    const uint8_t payload[] = {APP_SERIAL_ERR_COMMIT_RETRY, frame.command};
    AppSerialSendReliable(APP_SERIAL_TYPE_RESPONSE,
                          OF_Const::sError,
                          payload,
                          sizeof(payload),
                          frame.sequence);
}

bool OF_Serial::AppSerialTakeCalibrationCancel()
{
    const bool requested = appSerialCalibrationCancel;
    appSerialCalibrationCancel = false;
    return requested;
}

// Serial Buffer in Docked Mode should always be read by the main core on multicore systems.
void OF_Serial::SerialProcessingDocked()
{
    const bool calibrating =
        FW_Common::gunMode == FW_Const::GunMode_Calibration ||
        FW_Common::gunMode == FW_Const::GunMode_Verification;

    // The WebSocket page of the current session closed or was replaced.
    if(AppSerialTakeLinkLost())
        AppSerialAbandonSession();

    // ExecCalMode() is still inside the dispatch of the calibration command.
    // A request received while a calibration response is waiting for its ACK
    // is deferred, so process it explicitly at the next calibration poll.
    if(appSerialSessionActive &&
       appSerialDeferredValid &&
       !appSerialWaitingForAck &&
       (FW_Common::gunMode == FW_Const::GunMode_Calibration ||
        FW_Common::gunMode == FW_Const::GunMode_Verification)) {
        const AppSerialFrame_s deferredFrame = appSerialDeferredFrame;

        appSerialDeferredValid = false;
        AppSerialHandleFrame(deferredFrame);

        if(!appSerialSessionActive)
            return;
    }

    // The two-byte docking handshake intentionally remains unframed. Once it
    // succeeds, every App byte in both directions uses the framed protocol.
    // No new session can start until an abandoned calibration has been unwound.
    // Without a session both links are listened to (web configuration mode).
    if(!appSerialSessionActive && !calibrating) {
        if(!AppSerialPollDock(WebAppLink::SerialPort))
            AppSerialPollDock(WebAppLink::WebSocket);
    } else if(appSerialSessionActive) {
        AppSerialPollDock(WebAppSerial::IsWebSocket() ? WebAppLink::SerialPort : WebAppLink::WebSocket);
    }

    if(appSerialSessionActive) {
        AppSerialFrame_s frame;
        while(appSerialSessionActive && AppSerialReadFrame(frame))
            AppSerialHandleFrame(frame);
    }

    // A new App sent the raw dock handshake over an active session: the old App
    // is gone. End its session; the App's next dock retry starts a new one.
    if(appSerialRedockRequested)
        AppSerialAbandonSession();
}

bool OF_Serial::AppSerialDispatchCommit(const AppSerialFrame_s &frame,
                                        bool fullDisconnect)
{
    // A new commit also restarts an interrupted attempt.
    // Preserve the calibration data and the original hardware pin map
    // until the complete configuration has been saved successfully.
    if(frame.command == OF_Const::sCommitStart) {
        if(!appSerialPinsBeforeCommitValid) {
            memcpy(appSerialPinsBeforeCommit,
                   OF_Prefs::pins,
                   sizeof(appSerialPinsBeforeCommit));

            appSerialPinsBeforeCommitValid = true;
            FW_Common::buttons.Unset();
        }

        // Start the new transfer from the board defaults.
        // The App subsequently overwrites the custom pins, when enabled,
        // and always transmits the complete button mapping.
        OF_Prefs::LoadPresets();

        FW_Common::dockedSaving = true;
        appSerialCommitActive = true;
        appSerialCommitFailed = false;

        if(!AppSerialSendReliable(APP_SERIAL_TYPE_RESPONSE,
                                  frame.command,
                                  nullptr,
                                  0,
                                  frame.sequence)) {
            // Keep the received data and original hardware pin map so that
            // the App can start another complete transfer.
            appSerialCommitActive = false;
        }

        return true;
    }

    // Explicit reset commands remain available even if a transfer stopped.
    if(!appSerialCommitActive ||
       frame.command == OF_Const::sClearFlash ||
       frame.command == OF_Const::sRebootToBootloader)
        return false;

    switch(frame.command) {
        case OF_Const::sSave: {
            const bool complete = !appSerialCommitFailed;

            // EN: The refined lens values belong to the fitted camera: a different camera model
            //     starts again from its own record (the WebApp does the same, this is a guard).
            // IT: I valori della lente affinati appartengono alla cam montata: un modello di cam
            //     diverso riparte dal proprio record (la WebApp fa lo stesso, questa e' una protezione).
            if(complete && OpenFIRECamera::HasProfile() &&
               OF_Prefs::settings[OF_Const::cameraModel] != (uint32_t)OpenFIRECamera::Model()) {
                OF_Prefs::settings[OF_Const::cameraLensK1] = OF_Const::lensValueUnset;
                OF_Prefs::settings[OF_Const::cameraLensK2] = OF_Const::lensValueUnset;
                OF_Prefs::settings[OF_Const::cameraLensFocal] = OF_Const::lensValueUnset;
            }

            const bool saved =
                complete &&
                FW_Common::SavePreferences() == OF_Prefs::Error_Success;

            if(saved) {
                // Deinitialize the hardware using the pin map that was active
                // before the configuration transfer.
                FW_Common::PinsReset(appSerialPinsBeforeCommit);

                // Apply all newly saved runtime settings.
                FW_Common::CameraSet();
                FW_Common::SetMode(FW_Common::gunMode); // Riallineamento Square Advanced dopo il salvataggio. Con USE_SQUARE_ADVANCED disabilitato è praticamente ininfluente.
                FW_Common::FeedbackSet();
                FW_Common::UpdateBindings(true);

                #ifdef LED_ENABLE
                if(FW_Common::gunMode == FW_Const::GunMode_Docked) {
                    OF_RGB::LedUpdate(127, 127, 255);
                } else if(FW_Common::gunMode == FW_Const::GunMode_Pause) {
                    OF_RGB::SetLedPackedColor(
                        OF_Prefs::profiles[
                            OF_Prefs::currentProfile
                        ].color);
                }
                #endif // LED_ENABLE

                FW_Common::buttons.Begin();

                appSerialPinsBeforeCommitValid = false;
                FW_Common::dockedSaving = false;
            }

            // On failure, retain the configuration in RAM, the original
            // hardware pin map and the recovery guard for another attempt.
            appSerialCommitActive = false;

            static const char successText[] =
                " (Successfully saved to LittleFS Storage)";
            static const char failureText[] =
                " (Failed to save to LittleFS Storage)";

            const char *text = saved ? successText : failureText;
            const uint8_t textLength = (uint8_t)strlen(text);

            uint8_t payload[1 + sizeof(successText)];
            payload[0] = saved;
            memcpy(&payload[1], text, textLength);

            AppSerialSendReliable(APP_SERIAL_TYPE_RESPONSE,
                                  OF_Const::sSave,
                                  payload,
                                  (uint8_t)(1 + textLength),
                                  frame.sequence);

            #ifdef USES_DISPLAY
            // SavePreferences() skips its visual effects during an App commit.
            // Send the result before holding the OLED message so that the
            // display delay does not extend the App response time.
            if(FW_Common::OLED.display != nullptr) {
                FW_Common::OLED.ScreenModeChange(
                    saved ? ExtDisplay::Screen_SaveSuccess :
                            ExtDisplay::Screen_SaveError);

                // Same duration as the original save feedback patterns.
                delay(saved ? 285 : 410);
                FW_Common::RedrawDisplay();
            }
            #endif // USES_DISPLAY

            break;
        }

        case OF_Const::serialTerminator: {
            // End only this attempt: never reload flash over unsaved calibration.
            appSerialCommitActive = false;
            appSerialCommitFailed = false;

            AppSerialSendResponse(OF_Const::serialTerminator, nullptr, 0, true);
            if(fullDisconnect)
                AppSerialSessionEnd(); // Stay Docked with pending RAM.
            break;
        }

        case OF_Const::sCommitID:
            if(frame.length == sizeof(OF_Prefs::USBMap_t))
                memcpy(&OF_Prefs::usb, frame.payload, sizeof(OF_Prefs::USBMap_t));
            else appSerialCommitFailed = true;
            break;

        case OF_Const::sCommitToggles:
            if(!AppSerialReceiveRecord(frame.payload, frame.length,
                                       OF_Prefs::toggles,
                                       OF_Prefs::OFPresets.boolTypes_Strings,
                                       sizeof(OF_Prefs::toggles) / OF_Const::boolTypesCount))
                appSerialCommitFailed = true;
            break;

        case OF_Const::sCommitPins:
            if(!AppSerialReceiveRecord(frame.payload, frame.length,
                                       OF_Prefs::pins,
                                       OF_Prefs::OFPresets.boardInputs_Strings,
                                       sizeof(OF_Prefs::pins) / OF_Const::boardInputsCount))
                appSerialCommitFailed = true;
            break;

        case OF_Const::sCommitSettings:
            if(!AppSerialReceiveRecord(frame.payload, frame.length,
                                       OF_Prefs::settings,
                                       OF_Prefs::OFPresets.settingsTypes_Strings,
                                       sizeof(OF_Prefs::settings) / OF_Const::settingsTypesCount))
                appSerialCommitFailed = true;
            break;

        case OF_Const::sCommitBtns:
            if(!AppSerialReceiveRecord(frame.payload, frame.length,
                                       OF_Prefs::backupButtonDesc,
                                       OF_Prefs::OFPresets.boardInputs_Strings,
                                       sizeof(OF_Prefs::backupButtonDesc) / ButtonCount))
                appSerialCommitFailed = true;
            break;

        case OF_Const::sCommitProfile:
            if(!AppSerialReceiveRecord(frame.payload, frame.length,
                                       OF_Prefs::profiles,
                                       OF_Prefs::OFPresets.profSettingTypes_Strings,
                                       sizeof(uint32_t),
                                       true))
                appSerialCommitFailed = true;
            break;

        default:
            appSerialCommitFailed = true;
            appSerialCommitActive = false;
            AppSerialSendCommitError(frame);
            break;
    }

    return true;
}

void OF_Serial::AppSerialRestoreRunState()
{
    if(!FW_Common::justBooted)
        FW_Common::SetMode(FW_Const::GunMode_Run);
    else
        FW_Common::SetMode(FW_Const::GunMode_Init);

    FW_Common::SetRunMode(
        (FW_Const::RunMode_e)
        OF_Prefs::profiles[OF_Prefs::currentProfile].runMode);
}

void OF_Serial::AppSerialDispatchRequest(const AppSerialFrame_s &frame)
{
    const bool fullDisconnect =
        frame.command == OF_Const::serialTerminator &&
        frame.length == 2 &&
        frame.payload[0] == OF_Const::serialTerminator &&
        frame.payload[1] == OF_Const::serialTerminator;

    // Keep the profile stable until ExecCalMode() has restored or accepted it.
    if((FW_Common::gunMode == FW_Const::GunMode_Calibration ||
        FW_Common::gunMode == FW_Const::GunMode_Verification) &&
       frame.command != OF_Const::serialTerminator) {
        appSerialCalibrationCancel = true;
        AppSerialSendError();
        return;
    }

    if(AppSerialDispatchCommit(frame, fullDisconnect))
        return;

    // Do not use hardware with a partly updated configuration.
    if(appSerialPinsBeforeCommitValid) {
        switch(frame.command) {
        case OF_Const::sGetToggles:
        case OF_Const::sGetPins:
        case OF_Const::sGetSettings:
        case OF_Const::sGetBtns:
        case OF_Const::sGetProfile:
        case OF_Const::serialTerminator:
        case OF_Const::sClearFlash:
        case OF_Const::sRebootToBootloader:
            break;

        default:
            AppSerialSendCommitError(frame);
            return;
        }
    }

    switch(frame.command) {  

    case OF_Const::serialTerminator:
        if(FW_Common::gunMode == FW_Const::GunMode_Calibration ||
           FW_Common::gunMode == FW_Const::GunMode_Verification) {
            appSerialCalibrationCancel = true;

            // ExecCalMode() must consume the cancellation flag before
            // AppSerialSessionEnd() clears it.
            if(fullDisconnect) {
                AppSerialSendResponse(OF_Const::serialTerminator,
                                      nullptr,
                                      0,
                                      true);

                // Do not call AppSerialSessionEnd() here: it would clear
                // appSerialCalibrationCancel before ExecCalMode() consumes it.
                appSerialSessionActive = false;
            }

            break;
        }

        // A cancel can cross a calibration End already confirmed by trigger.
        // Only the explicit FE FE FE request disconnects an idle session.
        if(!fullDisconnect)
            break;

        AppSerialSendResponse(OF_Const::serialTerminator,
                              nullptr,
                              0,
                              true);

        AppSerialSessionEnd();

        if(appSerialPinsBeforeCommitValid)
            break; // Do not run with pending, partly updated configuration.

        AppSerialRestoreRunState();

        break;

    case OF_Const::sGetToggles:
        AppSerialSendRecords(frame.command, OF_Prefs::toggles,
                             OF_Prefs::OFPresets.boolTypes_Strings,
                             sizeof(OF_Prefs::toggles) / OF_Const::boolTypesCount);
        break;

    case OF_Const::sGetPins:
        AppSerialSendRecords(frame.command, OF_Prefs::pins,
                             OF_Prefs::OFPresets.boardInputs_Strings,
                             sizeof(OF_Prefs::pins) / OF_Const::boardInputsCount);
        break;

    case OF_Const::sGetSettings:
        AppSerialSendRecords(frame.command, OF_Prefs::settings,
                             OF_Prefs::OFPresets.settingsTypes_Strings,
                             sizeof(OF_Prefs::settings) / OF_Const::settingsTypesCount);
        break;

    case OF_Const::sGetBtns:
        AppSerialSendRecords(frame.command, OF_Prefs::backupButtonDesc,
                             OF_Prefs::OFPresets.boardInputs_Strings,
                             sizeof(OF_Prefs::backupButtonDesc) / ButtonCount);
        break;

    case OF_Const::sGetProfile:
    {
        bool sent = true;
        for(int prof = 0; prof < PROFILE_COUNT && sent; ++prof)
            sent = AppSerialSendRecords(frame.command,
                                        &OF_Prefs::profiles[prof],
                                        OF_Prefs::OFPresets.profSettingTypes_Strings,
                                        sizeof(uint32_t),
                                        prof,
                                        false);
        if(sent && AppSerialSendResponse(frame.command, nullptr, 0, true) &&
           appSerialPinsBeforeCommitValid)
            AppSerialSendCommitError(frame); // A reconnected App must save again.
        break;
    }

    case OF_Const::sIRTest:
        if(frame.length < 1) { AppSerialSendError(); break; } // malformed request: never act on stale bytes
        // Leaving test mode is always accepted, also when the camera stopped working
        // while testing: the App would otherwise report the camera error twice.
        // Optional second byte: irTestFlagLens = WebApp lens refinement (sLensInfo, then sLensSample).
        FW_Common::lensSamples = frame.payload[0] && frame.length >= 2 &&
                                 (frame.payload[1] & OF_Const::irTestFlagLens) != 0;
        if(frame.payload[0] && FW_Common::camNotAvailable) {
            FW_Common::lensSamples = false;
            AppSerialSendError(OF_Const::sErrCam);
        } else if(frame.payload[0]) {
            FW_Common::SetRunMode(FW_Const::RunMode_Processing);
            if(FW_Common::lensSamples)
                FW_Common::SendLensInfo();
        } else if(FW_Common::runMode == FW_Const::RunMode_Processing) {
            switch(OF_Prefs::profiles[OF_Prefs::currentProfile].runMode) {
            case FW_Const::RunMode_Normal:
                FW_Common::SetRunMode(FW_Const::RunMode_Normal);
                break;

            case FW_Const::RunMode_Average:
                FW_Common::SetRunMode(FW_Const::RunMode_Average);
                break;

            case FW_Const::RunMode_Average2:
                FW_Common::SetRunMode(FW_Const::RunMode_Average2);
                break;
            }
        }
        break;

    case OF_Const::sCaliProfile: {
        // Malformed request: never act on stale bytes (sCaliStart also needs the settings byte).
        if(frame.length < 2 || (frame.payload[0] == OF_Const::sCaliStart && frame.length < 3)) {
            AppSerialSendError();
            break;
        }
        const uint8_t operation = frame.payload[0];
        const uint8_t profile = frame.payload[1];

        FW_Common::SelectCalProfile(profile);

        const uint8_t currentProfile = OF_Prefs::currentProfile;

        if(!AppSerialSendResponse(
                OF_Const::sCurrentProf,
                &currentProfile,
                sizeof(currentProfile))) {
            AppSerialSendError();
            break;
        }

        switch(operation) {
        case OF_Const::sCaliProfile:
            // When used inside the payload, sCaliProfile means:
            // select the requested profile without starting calibration.
            break;

        case OF_Const::sCaliStart:
            if(FW_Common::camNotAvailable) {
                AppSerialSendError(OF_Const::sErrCam);
            } else {
                const uint8_t caliSettings = frame.payload[2];

                FW_Common::SetIrSensitivity(caliSettings & 0x0F);
                FW_Common::SetIrLayout(caliSettings >> 4);
                FW_Common::SetMode(FW_Const::GunMode_Calibration);
                // Optional fourth byte: older Apps send three bytes and keep the classic calibration.
                FW_Common::caliIrView = frame.length >= 4 &&
                                        (frame.payload[3] & OF_Const::caliFlagIrView) != 0;
                FW_Common::caliCorners = frame.length >= 4 &&
                                         (frame.payload[3] & OF_Const::caliFlagCorners) != 0;
                FW_Common::caliTolerant = frame.length >= 4 &&
                                          (frame.payload[3] & OF_Const::caliFlagTolerant) != 0;
                FW_Common::ExecCalMode(true);
                FW_Common::caliIrView = false;
                FW_Common::caliCorners = false;
                FW_Common::caliTolerant = false;

                // A full App disconnect received inside ExecCalMode()
                // first cancels calibration so that the backed-up profile
                // is restored, then completes the normal undock here.
                if(!appSerialSessionActive) {
                    AppSerialSessionEnd();
                    AppSerialRestoreRunState();
                }
            }
            break;
        }
        break;
    }

    #ifdef USES_SOLENOID
    case OF_Const::sTestSolenoid:
        OF_FFB::SetSolenoid(HIGH);
        delay(OF_Prefs::settings[OF_Const::solenoidOnLength]);
        OF_FFB::SetSolenoid(LOW);
        break;
    #endif

    #ifdef USES_RUMBLE
    case OF_Const::sTestRumble:
        // The App enables the test from its unsaved toggle: the saved map may have no rumble pin.
        if(OF_Prefs::pins[OF_Const::rumblePin] < 0)
            break;
        analogWrite(OF_Prefs::pins[OF_Const::rumblePin], OF_Prefs::settings[OF_Const::rumbleStrength]);
        delay(OF_Prefs::settings[OF_Const::rumbleInterval]);
        #ifdef ARDUINO_ARCH_ESP32
        analogWrite(OF_Prefs::pins[OF_Const::rumblePin], 0);
        #else
        digitalWrite(OF_Prefs::pins[OF_Const::rumblePin], LOW);
        #endif
        break;
    #endif

    #ifdef LED_ENABLE
    case OF_Const::sTestLEDR:
        OF_RGB::LedUpdate(255, 0, 0);
        break;
    case OF_Const::sTestLEDG:
        OF_RGB::LedUpdate(0, 255, 0);
        break;
    case OF_Const::sTestLEDB:
        OF_RGB::LedUpdate(0, 0, 255);
        break;
    #endif

    case OF_Const::sClearFlash:
        OF_Prefs::ResetPreferences();
        WebAppSerial::flush();
        #ifdef ARDUINO_ARCH_ESP32
            #ifdef OPENFIRE_WIRELESS_ENABLE
            if(TinyUSBDevices.onBattery) {
                // The dongle reset notification can be added separately.
            }
            #endif
            //esp_restart();
            esp_rom_software_reset_system();
        #else
            rp2040.reboot();
        #endif
        break;

    case OF_Const::sRebootToBootloader:
        WebAppSerial::flush();
        FW_Common::RebootToBootloader();
        break;

    default:
        break;
    }
}

bool OF_Serial::AppSerialSendRecords(uint8_t command,
                                     const void *data,
                                     const std::unordered_map<std::string_view, int> &fields,
                                     size_t dataSize,
                                     int profile,
                                     bool sendFinal)
{
    uint8_t payload[APP_SERIAL_MAX_PAYLOAD];

    const bool profileData = profile >= 0;
    const bool buttonData = data == OF_Prefs::backupButtonDesc;

    for(const auto &pair : fields) {
        if(pair.second < 0)
            continue;

        // CurrentProf belongs to the complete profile set and must therefore
        // be transmitted only once, together with the first profile.
        if(profileData &&
           pair.second == OF_Const::profCurrent &&
           profile != 0)
            continue;

        const size_t nameLength = pair.first.length();
        size_t pos = nameLength + 1;

        // Space for the field name, its terminator and the record metadata.
        if(pos + 2 > sizeof(payload)) {
            AppSerialSendError();
            return false;
        }

        memcpy(payload, pair.first.data(), nameLength);
        payload[nameLength] = '\0';

        if(profileData) {
            if(pair.second == OF_Const::profCurrent) {
                payload[pos++] = (uint8_t)sizeof(uint8_t);
                payload[pos++] = (uint8_t)OF_Prefs::currentProfile;
            } else {
                const size_t valueSize =
                    pair.second == OF_Const::profName ?
                    sizeof(OF_Prefs::ProfileData_s::name) :
                    dataSize;

                if(pos + 2 + valueSize > sizeof(payload)) {
                    AppSerialSendError();
                    return false;
                }

                payload[pos++] = (uint8_t)valueSize;
                payload[pos++] = (uint8_t)profile;

                memcpy(&payload[pos],
                       (const uint8_t*)data + (dataSize * pair.second),
                       valueSize);

                pos += valueSize;
            }
        } else {
            // The last button entry is intentionally not managed by the App,
            // preserving the behaviour of the original implementation.
            if(buttonData &&
               pair.second >= ButtonCount - 1)
                continue;

            if(pos + 1 + dataSize > sizeof(payload)) {
                AppSerialSendError();
                return false;
            }

            payload[pos++] = (uint8_t)dataSize;

            memcpy(&payload[pos],
                   (const uint8_t*)data + (dataSize * pair.second),
                   dataSize);

            pos += dataSize;
        }

        if(!AppSerialSendResponse(command,
                                  payload,
                                  (uint8_t)pos))
            return false;
    }

    if(!sendFinal)
        return true;

    return AppSerialSendResponse(command, nullptr, 0, true);
}

bool OF_Serial::AppSerialReceiveRecord(
    const uint8_t *payload,
    uint8_t length,
    void *data,
    const std::unordered_map<std::string_view, int> &fields,
    size_t dataSize,
    bool profileData)
{
    if(payload == nullptr || length < 2)
        return false;

    const bool buttonData = data == OF_Prefs::backupButtonDesc;

    uint8_t nameLength = 0;

    while(nameLength < length &&
          payload[nameLength] != '\0')
        ++nameLength;

    // At least the string terminator and value-size byte must be present.
    if(nameLength >= length ||
       nameLength + 1 >= length)
        return false;

    const std::string_view fieldName(
        (const char*)payload,
        nameLength);

    size_t pos = nameLength + 1;
    const uint8_t valueSize = payload[pos++];

    // One lookup is sufficient and avoids scanning the field name again.
    const auto field = fields.find(fieldName);

    // Every frame contains exactly one record, therefore an unknown field
    // can be ignored safely for forward compatibility.
    if(field == fields.end())
        return true;

    const int index = field->second;

    if(index < 0)
        return true;

    if(profileData) {
        if(index == OF_Const::profCurrent) {
            // CurrentProf is transported as one byte even though the runtime
            // variable uses the native unsigned-integer type.
            if(valueSize != sizeof(uint8_t) ||
               pos + valueSize != length)
                return false;

            const uint8_t currentProfile = payload[pos];

            if(currentProfile >= PROFILE_COUNT)
                return false;

            OF_Prefs::currentProfile = currentProfile;
            return true;
        }

        // Every ordinary profile record also contains the profile number.
        if(pos >= length)
            return false;

        const uint8_t profNum = payload[pos++];

        if(profNum >= PROFILE_COUNT)
            return false;

        const size_t expectedSize =
            index == OF_Const::profName ?
            sizeof(OF_Prefs::ProfileData_s::name) :
            dataSize;

        if(valueSize != expectedSize ||
           pos + valueSize != length)
            return false;

        memcpy((uint8_t*)&OF_Prefs::profiles[profNum] +
                   (dataSize * index),
               &payload[pos],
               valueSize);

        return true;
    }

    if(valueSize != dataSize ||
       pos + valueSize != length)
        return false;

    // The last button entry is intentionally not managed by the App.
    if(buttonData &&
       index >= ButtonCount - 1)
        return true;

    memcpy((uint8_t*)data + (dataSize * index),
           &payload[pos],
           valueSize);

    return true;
}

void OF_Serial::PrintResults()
{
    if(millis() - lastPrintMillis < 100)
        return;

    #ifdef OPENFIRE_WIRELESS_ENABLE        
        if (!(TinyUSBDevices.onBattery ? SerialWireless : TinyUSBDevice.mounted())) { // [ESP32_PORT] poi decide come sistemare per bene ma così dovrebbe andare bene
    #else
    if(!Serial) {
    #endif
        FW_Common::stateFlags |= FW_Const::StateFlagsDtrReset;
        return;
    }

    if(FW_Common::stateFlags & FW_Const::StateFlag_PrintPreferences) {
        FW_Common::stateFlags &= ~FW_Const::StateFlag_PrintPreferences;

        // Prints basic storage device information
        // an estimation of storage used, though doesn't take extended prefs into account.
        if(FW_Common::stateFlags & FW_Const::StateFlag_PrintPreferencesStorage) {
            FW_Common::stateFlags &= ~FW_Const::StateFlag_PrintPreferencesStorage;
            
            #ifdef SAMCO_FLASH_ENABLE
                unsigned int required = OF_Prefs::Size();

            #ifndef PRINT_VERBOSE
                if(required < flash.size())
                    return;
            #endif

                Serial.print("NV Storage capacity: ");
                Serial.print(flash.size());
                Serial.print(", required size: ");
                Serial.println(required);

            #ifdef PRINT_VERBOSE
                Serial.print("Profile struct size: ");
                Serial.print((unsigned int)sizeof(OF_Prefs::profileData_t));
                Serial.print(", Profile data array size: ");
                Serial.println((unsigned int)sizeof(OF_Prefs::profiles));
            #endif

            #endif // SAMCO_FLASH_ENABLE
        }

        // prints all stored preferences information in a table
        Serial.print("Default Profile: ");
        Serial.println(OF_Prefs::profiles[OF_Prefs::currentProfile].name);
        
        Serial.println("Profiles:");
        for(uint i = 0; i < PROFILE_COUNT; ++i) {
            // report if a profile has been cal'd
            if(OF_Prefs::profiles[i].topOffset && OF_Prefs::profiles[i].bottomOffset &&
              OF_Prefs::profiles[i].leftOffset && OF_Prefs::profiles[i].rightOffset) {
                size_t len = strlen(OF_Prefs::profiles[i].name);
                Serial.print(OF_Prefs::profiles[i].name);
                while(len < 18) {
                    Serial.print(' ');
                    ++len;
                }
                Serial.print("Top: ");
                Serial.print(OF_Prefs::profiles[i].topOffset);
                Serial.print(", Bottom: ");
                Serial.print(OF_Prefs::profiles[i].bottomOffset);
                Serial.print(", Left: ");
                Serial.print(OF_Prefs::profiles[i].leftOffset);
                Serial.print(", Right: ");
                Serial.print(OF_Prefs::profiles[i].rightOffset);
                Serial.print(", TLled: ");
                Serial.print(OF_Prefs::profiles[i].TLled);
                Serial.print(", TRled: ");
                Serial.print(OF_Prefs::profiles[i].TRled);
                //Serial.print(", AdjX: ");
                //Serial.print(OF_Prefs::profiles[i].adjX);
                //Serial.print(", AdjY: ");
                //Serial.print(OF_Prefs::profiles[i].adjY);
                Serial.print(" IR: ");
                Serial.print((unsigned int)OF_Prefs::profiles[i].irSens);
                Serial.print(" Mode: ");
                Serial.print((unsigned int)OF_Prefs::profiles[i].runMode);
                Serial.print(" Layout: ");
                if(OF_Prefs::profiles[i].irLayout)
                    Serial.println("Diamond");
                else Serial.println("Square");
            }
        }
        /*
        Serial.print(finalX);
        Serial.print(" (");
        Serial.print(MoveXAxis);
        Serial.print("), ");
        Serial.print(finalY);
        Serial.print(" (");
        Serial.print(MoveYAxis);
        Serial.print("), H ");
        Serial.println(mySamco.H());*/

        //Serial.print("conMove ");
        //Serial.print(conMoveXAxis);
        //Serial.println(conMoveYAxis);
        
        if(FW_Common::stateFlags & FW_Const::StateFlag_PrintSelectedProfile) {
            FW_Common::stateFlags &= ~FW_Const::StateFlag_PrintSelectedProfile;

            // Print selected profile
            Serial.print("Profile: ");
            Serial.println(OF_Prefs::profiles[OF_Prefs::currentProfile].name);

            // Print current sensitivity
            Serial.print("IR Camera Sensitivity: ");
            Serial.println((int)OF_Prefs::profiles[OF_Prefs::currentProfile].irSens);

            // Subroutine that prints current runmode
            if(FW_Common::runMode < FW_Const::RunMode_Count) {
                Serial.print("Mode: ");
                Serial.println(FW_Const::RunModeLabels[FW_Common::runMode]);
            }

            #ifdef USES_RUMBLE
                Serial.print("Rumble enabled: ");
                if(OF_Prefs::toggles[OF_Const::rumble])
                    Serial.println("True");
                else Serial.println("False");
            #endif // USES_RUMBLE

            #ifdef USES_SOLENOID
                Serial.print("Solenoid enabled: ");
                if(OF_Prefs::toggles[OF_Const::solenoid]) {
                    Serial.println("True");
                    Serial.print("Rapid fire enabled: ");
                    if(OF_Prefs::toggles[OF_Const::autofire])
                        Serial.println("True");
                    else Serial.println("False");

                    Serial.print("Burst fire enabled: ");
                    if(OF_FFB::burstFireActive)
                        Serial.println("True");
                    else Serial.println("False");
                }
                else Serial.println("False");
            #endif // USES_SOLENOID

            // #ifdef ARDUINO_ARCH_RP2040 // [ESP32_PORT] per ESP32
            #ifdef DUAL_CORE
                Serial.println("Running on dual cores.");
            #else
                Serial.println("Running on one core.");
            #endif // DUAL_CORE
            // #endif // ARDUINO_ARCH_RP2040 // [ESP32_PORT] per ESP32

            Serial.printf("Firmware version: v%.1f"
                          #ifdef GIT_HASH
                          "-%s"
                          #endif // GIT_ HASH);
                          , OPENFIRE_VERSION
                          #ifdef GIT_HASH
                          , GIT_HASH
                          #endif // GIT_HASH
                          );
        }
                    
        lastPrintMillis = millis();
    }
}

#ifdef DEBUG_SERIAL
void OF_Serial::PrintDebugSerial()
{
    // only print every second
    if(millis() - serialDbMs >= 1000 && Serial) {
        Serial.print("mode ");
        Serial.print(FW_Common::gunMode);
        Serial.print(", IR pos fps ");
        Serial.print(irPosCount);
        Serial.print(", loop/sec ");
        Serial.print(frameCount);

        /*
        Serial.print(", Mouse X,Y ");
        Serial.print(FW_Common::conMoveXAxis);
        Serial.print(",");
        Serial.println(FW_Common::conMoveYAxis);
        */
        
        frameCount = 0;
        irPosCount = 0;
        serialDbMs = millis();
    }
}
#endif // DEBUG_SERIAL

// ============ [ESP32_PORT] ============
// restore Serial after it was redefined for serial connections / ripristino di Serial dopo definizione per connessione seriali ==============
#ifdef OPENFIRE_WIRELESS_ENABLE
    #undef Serial
    #ifdef AUX_SERIAL
        #define Serial AUX_SERIAL
        #undef AuxSerial
    #endif
#endif // OPENFIRE_WIRELESS_ENABLE
// ============ [ESP32_PORT] ============
// restore Serial after it was redefined for serial connections / fine ripristino di Serial dopo definizione per connessione seriali ==============
