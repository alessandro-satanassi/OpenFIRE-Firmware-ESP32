/*!
 * @file main.cpp
 * @brief main SCOPE_DONGLE
 * @n CPP main SCOPE_DONGLE
 *
 * @copyright alessandro-satanassi, https://github.com/alessandro-satanassi, 2026
 * @copyright GNU Lesser General Public License
 *
 * @author [Alessandro Satanassi](alessandro@cittini.it)
 * @version V1.0
 * @date 2026
 */

#include <Arduino.h>
#include <SPI.h>

// ===================================================================================
// HARDWARE ABSTRACTION: OPTIONAL GRAPHICS MANAGEMENT / GESTIONE GRAFICA OPZIONALE
// ===================================================================================
// The scope dongle uses the same ST7735 80x160 display of the lightgun dongle, driven by LovyanGFX.
// Preprocessor directives (#ifdef) keep in the final binary only the code
// needed by the target board.
// /
// Il dongle del mirino usa lo stesso display ST7735 80x160 del dongle della lightgun, pilotato da LovyanGFX.
// Le direttive preprocessore (#ifdef) lasciano nel binario finale solo il codice
// necessario alla board target.

#ifdef USES_DISPLAY
  #include "OpenFIRE_logo.h"
  #ifdef USE_LOVYAN_GFX
    #define LGFX_USE_V1
    #include <LovyanGFX.hpp>
    #include "LGFX_096_ST7735S_80x160.hpp"

    LGFX tft;

    #define WHITE            TFT_WHITE
    #define BLACK            TFT_BLACK
    #define BLUE             TFT_BLUE
    #define RED              TFT_RED
    #define MAGENTA          TFT_MAGENTA
    #define GREEN            TFT_GREEN
    #define CYAN             TFT_CYAN
    #define YELLOW           TFT_YELLOW
    #define BROWN            TFT_BROWN
    #define GRAY             TFT_LIGHTGRAY
    #define ORANGE           TFT_ORANGE
  #endif // USE_LOVYAN_GFX

#endif // USES_DISPLAY

//#include "OpenFIRE-SCOPE-DONGLE-version.h"

#include "OpenFIRE_Wireless_Scope.h"
#include "OpenFIRE_Scope_Dongle_USB.h"

/*
CPU frequency: uncomment to force it (80, 160 or 240 MHz). Commented out = 240 MHz.
/
Frequenza della CPU: decommentare per forzarla (80, 160 o 240 MHz). Commentato = 240 MHz.
*/
//#define SCOPE_DONGLE_CPU_FREQ_MHZ 240

#ifdef USES_DISPLAY
  bool display_init = false;

  // Rotation of the display, as in the lightgun dongle / Rotazione del display, come nel dongle della lightgun
  #define SCOPE_DONGLE_DISPLAY_ROTATION 3

  // How long the OpenFIRE logo stays on screen at power on / Quanto resta a schermo il logo OpenFIRE all'accensione
  #define SCOPE_DONGLE_LOGO_TIME_MS 3000
#endif // USES_DISPLAY

// EN: LilyGO T-Dongle-C5: the DotStar APA102 of the board is wired to the SCLK (GPIO 6) and the MOSI (GPIO 2) of the
//     display (not to GPIO 4/5 as in the V1.1 schematic: checked on the board), so it reads every drawing of the
//     display as colours (white, then greens). It has no CS: once paired (the display no longer changes) an "off"
//     goes on the same SPI with the CS of the display high (the display ignores it), at 4 MHz (APA102 at most 30 MHz,
//     display at 80 MHz): 32 bytes, about 70 us. During the search and while free it stays coloured (accepted).
//     Without the display nothing reaches the LED and it stays off.
// IT: LilyGO T-Dongle-C5: il DotStar APA102 della scheda e' collegato allo SCLK (GPIO 6) e al MOSI (GPIO 2) del
//     display (non ai GPIO 4/5 come nello schema V1.1: verificato sulla scheda), quindi legge ogni disegno del
//     display come colori (bianco, poi verdi). Non ha CS: una volta abbinato (il display non cambia piu') si manda uno
//     "spento" sullo stesso SPI con il CS del display alto (il display lo ignora), a 4 MHz (APA102 al massimo 30 MHz,
//     display a 80 MHz): 32 byte, circa 70 us. Durante la ricerca e da libero resta colorato (accettato).
//     Senza display al LED non arriva niente e resta spento.
#if defined(ARDUINO_LILYGO_T_DONGLE_C5) && defined(USES_DISPLAY) && defined(USE_LOVYAN_GFX)
  #define DOTSTAR_OFF_SPI_HZ 4000000
  static void dotstarOff() {
    if (!display_init) return;
    // EN: start frame, LED off (brightness 0, black), reset + end frame; twice: an SK9822 (APA102 clone) shows it only
    //     at the next start frame.
    // IT: frame iniziale, LED spento (luminosita' 0, nero), reset + frame finale; due volte: un SK9822 (clone
    //     dell'APA102) lo mostra solo al frame iniziale successivo.
    static const uint8_t off[32] = { 0x00, 0x00, 0x00, 0x00, 0xE0, 0x00, 0x00, 0x00,
                                     0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
                                     0x00, 0x00, 0x00, 0x00, 0xE0, 0x00, 0x00, 0x00,
                                     0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00 };
    tft.waitDMA();
    lgfx::IBus *bus = tft.getPanel()->getBus();
    const uint32_t clock = bus->getClock();
    bus->setClock(DOTSTAR_OFF_SPI_HZ);
    bus->beginTransaction();
    bus->writeBytes(off, sizeof(off), true, false);
    bus->wait();
    bus->endTransaction();
    bus->setClock(clock);   // EN: the display at its speed again / IT: il display di nuovo alla sua velocita'
  }
#else
  static inline void dotstarOff() {}
#endif // ARDUINO_LILYGO_T_DONGLE_C5 && USES_DISPLAY && USE_LOVYAN_GFX

// EN: Channel and state of the dongle on the display, to the right of the small logo: "FREE" or the paired player.
// IT: Canale e stato del dongle sul display, a destra del logo piccolo: "FREE" oppure il giocatore abbinato.
#if defined(SCOPE_DONGLE_USB_DEBUG) && defined(USES_DISPLAY) && defined(USE_LOVYAN_GFX)
  // EN: The display is also drawn by the task of the USB diagnostics: one at a time.
  // IT: Il display lo disegna anche il task della diagnostica USB: uno alla volta.
  static SemaphoreHandle_t g_tftMutex = NULL;
#endif // SCOPE_DONGLE_USB_DEBUG

void showScopeDongleState() {
  #ifdef USES_DISPLAY
    #ifdef USE_LOVYAN_GFX
      if (!display_init) return;
      #ifdef SCOPE_DONGLE_USB_DEBUG
      xSemaphoreTake(g_tftMutex, portMAX_DELAY);
      #endif // SCOPE_DONGLE_USB_DEBUG
      tft.fillRect(64, 20, 96, 60, BLACK);
      tft.setTextSize(2);
      tft.setTextColor(WHITE, BLACK);
      tft.setCursor(70, 28);
      tft.printf("CH %u", WirelessScope.channel);
      tft.setCursor(70, 52);
      if (WirelessScope.link_state >= SCOPE_LINK_STATE::SCOPE_LINK_PAIRED) tft.printf("P%u", WirelessScope.player);
      else tft.print("FREE");
      // EN: paired: the display no longer changes, the LED is turned off once here. / IT: abbinato: il display non cambia piu', il LED si spegne qui una volta.
      if (WirelessScope.link_state >= SCOPE_LINK_STATE::SCOPE_LINK_PAIRED) dotstarOff();
      #ifdef SCOPE_DONGLE_USB_DEBUG
      xSemaphoreGive(g_tftMutex);
      #endif // SCOPE_DONGLE_USB_DEBUG
    #endif // USE_LOVYAN_GFX
  #endif // USES_DISPLAY
}

// EN: Channel search animation in the right area of the display (same style as the lightgun dongle), stopped
//     cooperatively so the SPI bus is never left locked. Lowest priority (1): never delays USB or Wi-Fi.
// IT: Animazione di ricerca canale nella parte destra del display (stesso stile del dongle della lightgun), fermata
//     in modo cooperativo cosi' il bus SPI non resta mai bloccato. Priorita' minima (1): non rallenta mai USB o Wi-Fi.
#if defined(USES_DISPLAY) && defined(USE_LOVYAN_GFX)
static volatile bool g_scanAnimStop = false;
static volatile bool g_scanAnimRunning = false;

static void scanAnimTask(void *param) {
  static const char *const frames[4] = { "   o   ", "  (o)  ", " ((o)) ", "(((o)))" };
  const uint8_t baseX = 75;
  const uint8_t baseY = 44;
  uint8_t idx = 0;

  if (!g_scanAnimStop) {
    #ifdef SCOPE_DONGLE_USB_DEBUG
    xSemaphoreTake(g_tftMutex, portMAX_DELAY);
    #endif // SCOPE_DONGLE_USB_DEBUG
    tft.fillRect(64, 20, 96, 52, BLACK);
    tft.setTextSize(1);
    tft.setTextColor(WHITE, BLACK);
    tft.setCursor(baseX + 12, baseY - 20);
    tft.print("Searching");
    tft.setCursor(baseX + 3, baseY - 10);
    tft.print("best channel");
    tft.setCursor(baseX, baseY);
    tft.print("Scanning WiFi");
    #ifdef SCOPE_DONGLE_USB_DEBUG
    xSemaphoreGive(g_tftMutex);
    #endif // SCOPE_DONGLE_USB_DEBUG
  }

  while (!g_scanAnimStop) {
    #ifdef SCOPE_DONGLE_USB_DEBUG
    xSemaphoreTake(g_tftMutex, portMAX_DELAY);
    #endif // SCOPE_DONGLE_USB_DEBUG
    tft.setTextSize(1);
    tft.setTextColor(RED, BLACK);
    tft.setCursor(baseX + 18, baseY + 14);
    tft.print(frames[idx]);
    #ifdef SCOPE_DONGLE_USB_DEBUG
    xSemaphoreGive(g_tftMutex);
    #endif // SCOPE_DONGLE_USB_DEBUG
    idx = (uint8_t)((idx + 1) & 3);
    for (uint8_t s = 0; s < 6 && !g_scanAnimStop; s++) vTaskDelay(pdMS_TO_TICKS(25));
  }

  g_scanAnimRunning = false;
  vTaskDelete(NULL);
}

static void startScanAnim() {
  if (!display_init || g_scanAnimRunning) return;
  g_scanAnimStop = false;
  g_scanAnimRunning = true;
  if (xTaskCreate(scanAnimTask, "scanAnim", 2048, NULL, 1, NULL) != pdPASS) g_scanAnimRunning = false;
}

static void stopScanAnim() {
  if (!g_scanAnimRunning) return;
  g_scanAnimStop = true;
  while (g_scanAnimRunning) vTaskDelay(pdMS_TO_TICKS(5));
}
#else
static inline void startScanAnim() {}
static inline void stopScanAnim() {}
#endif // USES_DISPLAY && USE_LOVYAN_GFX

#if defined(SCOPE_DONGLE_USB_DEBUG) && defined(USES_DISPLAY) && defined(USE_LOVYAN_GFX)
// EN: USB diagnostics on the bottom line every 500 ms, also while setup() waits for the scope.
// IT: Diagnostica USB sull'ultima riga ogni 500 ms, anche mentre setup() aspetta il mirino.
static void usbDebugTask(void *param) {
  vTaskDelay(pdMS_TO_TICKS(SCOPE_DONGLE_LOGO_TIME_MS + 1000));   // after the logo / dopo il logo
  for (;;) {
    char text[40];
    scopeUsbDebugText(text, sizeof(text));
    xSemaphoreTake(g_tftMutex, portMAX_DELAY);
    tft.fillRect(0, 72, 160, 8, BLACK);
    tft.setTextSize(1);
    tft.setTextColor(WHITE, BLACK);
    tft.setCursor(0, 72);
    tft.print(text);
    tft.setTextSize(2);
    if (WirelessScope.link_state >= SCOPE_LINK_STATE::SCOPE_LINK_PAIRED) dotstarOff();   // debug only / solo debug
    xSemaphoreGive(g_tftMutex);
    vTaskDelay(pdMS_TO_TICKS(500));
  }
}
#endif // SCOPE_DONGLE_USB_DEBUG

// EN: The messages to the PC daemon over the USB (channel chosen, paired with the player, free again) are sent
//     by the USB task by itself at every change: see OpenFIRE_Scope_Dongle_USB.
// IT: I messaggi al demone del PC sulla USB (canale scelto, abbinato con il giocatore, tornato libero) li manda
//     da solo il task della USB a ogni cambio: vedi OpenFIRE_Scope_Dongle_USB.

// ===================================================================================
// MAIN SETUP
// ===================================================================================

// The main show!
void setup() { 

  #ifdef SCOPE_DONGLE_CPU_FREQ_MHZ
    setCpuFrequencyMhz(SCOPE_DONGLE_CPU_FREQ_MHZ);
  #endif // SCOPE_DONGLE_CPU_FREQ_MHZ

  // 0. EN: USB with the PC first: the dongle answers WHOAMI from power on (OF_SCOPE:BOOT during the channel search).
  //    IT: Prima la USB con il PC: il dongle risponde a WHOAMI dall'accensione (OF_SCOPE:BOOT durante la ricerca del canale).
  scopeUsbBegin();

  // 1. HARDWARE INITIALIZATION / INIZIALIZZAZIONE HARDWARE (Video Feedback)
  #ifdef USES_DISPLAY
    #ifdef USE_LOVYAN_GFX
      display_init = tft.init();
      if(display_init) {
        tft.setSwapBytes(true);
        tft.setColorDepth(16);
        tft.setRotation(SCOPE_DONGLE_DISPLAY_ROTATION);

        // OpenFIRE logo, same position as the lightgun dongle / logo OpenFIRE, stessa posizione del dongle della lightgun
        tft.fillScreen(BLACK);
        tft.pushImage(10, 1, LOGO_RGB_ALPHA_OPEN_WIDTH, LOGO_RGB_ALPHA_OPEN_HEIGHT, (uint16_t *)logo_rgb_alpha_open);
        vTaskDelay(pdMS_TO_TICKS(SCOPE_DONGLE_LOGO_TIME_MS));

        // Banner and small logo, shown during the channel search / banner e logo piccolo, mostrati durante la ricerca del canale
        tft.fillScreen(BLACK);
        tft.drawBitmap(40, 0, customSplashBanner, CUSTSPLASHBANN_WIDTH, CUSTSPLASHBANN_HEIGHT, BLUE);
        tft.pushImage(9, 24, LOGO_RGB_ALPHA_WIDTH, LOGO_RGB_ALPHA_HEIGHT, (uint16_t *)logo_rgb_alpha);
        tft.setTextSize(2);
        tft.setTextColor(WHITE);
        #ifdef SCOPE_DONGLE_USB_DEBUG
        static StaticSemaphore_t tftMutexMem;   // fixed: never NULL / fisso: mai NULL
        g_tftMutex = xSemaphoreCreateMutexStatic(&tftMutexMem);
        xTaskCreate(usbDebugTask, "usbDebug", 3072, NULL, 1, NULL);
        #endif // SCOPE_DONGLE_USB_DEBUG
      }
    #endif // USE_LOVYAN_GFX
  #endif // USES_DISPLAY

  // ===================================================================================
  // WIRELESS / WIRELESS
  // ===================================================================================
  // The dongle chooses the freest channel, starts its access point and waits for a scope.
  // /
  // Il dongle sceglie il canale piu' libero, avvia il suo access point e aspetta un mirino.
  startScanAnim();
  WirelessScope.begin();                    // channel search, access point, video task / ricerca del canale, access point, task del video
  stopScanAnim();
  showScopeDongleState();                   // channel, free / canale, libero

  // EN: Waits for a scope and pairs (blocking). It returns false at a RESCAN from the PC: the loop does it.
  // IT: Aspetta un mirino e si abbina (bloccante). Torna false a un RESCAN dal PC: lo fa il loop.
  if (WirelessScope.connection_scope_dongle()) showScopeDongleState();   // paired player / giocatore abbinato

}

// ===================================================================================
// MAIN LOOP
// ===================================================================================

void loop()
{
  // EN: RESCAN;SKIP from the PC daemon, accepted only while free: new channel search without the channels of the other dongles.
  // IT: RESCAN;SKIP dal demone del PC, accettato solo da libero: nuova ricerca del canale senza i canali degli altri dongle.
  if (WirelessScope.rescan_request) {
    startScanAnim();
    WirelessScope.rescanChannel();
    stopScanAnim();
    showScopeDongleState();
  }

  // EN: Scope of the pair not active (free, after a RESCAN, or bound and waiting for its scope): waits for it.
  //     Active: keepalives and repeated Confirms, without blocking.
  // IT: Mirino della coppia non attivo (libero, dopo un RESCAN, o legato e in attesa del suo mirino): lo aspetta.
  //     Attivo: keepalive e Conferme ripetute, senza bloccare.
  if (!WirelessScope.peerActive()) {
    showScopeDongleState();
    if (WirelessScope.connection_scope_dongle()) showScopeDongleState();
  } else {
    WirelessScope.pairService();
  }

  vTaskDelay(pdMS_TO_TICKS(1)); // Let's give the microcontroller some breathing room to avoid resets triggered by the Task Watchdog. / diamo un po' di respiro al micro per non incorrere in reset dal Task Watchdog
}
