/*!
 * @file OpenFIRE_Wireless_Scope.cpp
 * @brief Library for OpenFIRE wireless scope with Wifi6 5Ghz UDP no ACK
 * @n CPP Library for OpenFIRE wireless scope with Wifi6 5Ghz UDP no ACK
 *
 * @copyright alessandro-satanassi, https://github.com/alessandro-satanassi, 2026
 * @copyright GNU Lesser General Public License
 *
 * @author [Alessandro Satanassi](alessandro@cittini.it)
 * @version V1.0
 * @date 2026
 */

#if defined(OPENFIRE_WIRELESS_ENABLE) && defined(ARDUINO_ARCH_ESP32)

#include "OpenFIRE_Wireless_Scope.h"
#include "freertos/semphr.h"
#include "lwip/sockets.h"
#ifdef ANTENNA_SWITCH_GPIO
  #include "driver/gpio.h"
  #include "esp_rom_sys.h"
#endif // ANTENNA_SWITCH_GPIO
#ifdef SCOPE_DONGLE
  #include "esp_timer.h"
#endif // SCOPE_DONGLE
#ifdef SCOPE
  #include "freertos/queue.h"
#endif // SCOPE

WirelessScope_ WirelessScope;

static const uint8_t g_scopeChannels[OPENFIRE_SCOPE_N_CHANNELS] = OPENFIRE_SCOPE_CHANNELS;

// ===================================================================================
// COMMON RADIO SETTINGS / IMPOSTAZIONI RADIO COMUNI
// ===================================================================================
// EN: Called after WiFi.mode(), on the interface in use (STA on the scope, AP on the dongle).
// IT: Chiamata dopo WiFi.mode(), sull'interfaccia in uso (STA sul mirino, AP sul dongle).
void WirelessScope_::applyRadioSettings(wifi_interface_t ifx) {
  // EN: Country: with "IT" the channels 36-48 are allowed. Without ieee80211d the setting never changes.
  // IT: Paese: con "IT" i canali 36-48 sono permessi. Senza ieee80211d l'impostazione non cambia mai.
  esp_wifi_set_country_code(OPENFIRE_WIFI_COUNTRY, false);

  esp_wifi_set_band_mode(WIFI_BAND_MODE_5G_ONLY);   // 5 GHz only / solo 5 GHz

  // EN: Wi-Fi 6 (11ax) and the older 5 GHz protocols. / IT: Wi-Fi 6 (11ax) e i protocolli a 5 GHz precedenti.
  wifi_protocols_t protocols = {};
  protocols.ghz_5g = WIFI_PROTOCOL_11A | WIFI_PROTOCOL_11N | WIFI_PROTOCOL_11AC | WIFI_PROTOCOL_11AX;
  esp_wifi_set_protocols(ifx, &protocols);

  wifi_bandwidths_t bandwidths = {};
  bandwidths.ghz_5g = WIFI_BW20;                     // 20 MHz
  esp_wifi_set_bandwidths(ifx, &bandwidths);

  esp_wifi_set_max_tx_power(OPENFIRE_WIFI_POWER);

  // EN: No power save: otherwise the access point holds the packets until the scope wakes up (100 ms and more).
  // IT: Niente risparmio energetico: altrimenti l'access point trattiene i pacchetti finche' il mirino non si sveglia (100 ms e oltre).
  esp_wifi_set_ps(WIFI_PS_NONE);
}

#ifdef SCOPE_DONGLE
static void scopeVideoInit();   // video queue and task, below / coda e task del video, piu' sotto
static void videoFlush();       // empties the video queue, below / svuota la coda del video, piu' sotto
static void scopeVideoEnsure(); // starts the video task again if needed, below / riavvia il task del video se serve, piu' sotto
#endif // SCOPE_DONGLE

#ifdef SCOPE
static void scopeRxQueueInit();     // static video RX queue, below / coda statica RX video, piu' sotto
static void scopeRxInit();          // video reception task, below / task ricezione video, piu' sotto

// EN: Pair of the scope, in RAM only: BSSID and channel of its dongle, fixed until the restart of the scope.
//     Bound only when the dongle answers OK on the hidden name made from the MAC of this scope: that name exists
//     only once the dongle has bound itself to this scope, so the two sides never disagree.
//     Before it, the dongle that gave the OK on the visible network is only a candidate: if its first keepalive is
//     lost, the dongle frees itself after 3 s and another scope may take it. The candidate is tried first; it is
//     given up if, still visible, it refuses this scope twice (another scope is on it) or after 15 s without an OK.
// IT: Coppia del mirino, solo in RAM: BSSID e canale del suo dongle, fissi fino al riavvio del mirino.
//     Legato solo quando il dongle risponde OK sul nome nascosto ricavato dal MAC di questo mirino: quel nome esiste
//     solo dopo che il dongle si e' legato a questo mirino, quindi le due parti non sono mai in disaccordo.
//     Prima, il dongle che ha dato l'OK sulla rete visibile e' solo un candidato: se il suo primo keepalive si perde,
//     il dongle si libera dopo 3 s e un altro mirino puo' prenderlo. Il candidato si prova per primo; si lascia se,
//     ancora visibile, rifiuta questo mirino due volte (c'e' un altro mirino) o dopo 15 s senza un OK.
#define SCOPE_CAND_KEEP_MS       15000
#define SCOPE_CAND_REFUSALS      2
static volatile bool     g_bound = false;
static uint8_t           g_boundBssid[6];
static uint8_t           g_boundCh = 0;
static bool              g_cand = false;
static uint8_t           g_candBssid[6];
static uint8_t           g_candCh = 0;
static uint32_t          g_candOkMs = 0;
static uint8_t           g_candRefused = 0;
static volatile uint32_t g_pairNonce = 0;   // nonce of the pairing in use, also in the keepalives / numero casuale dell'abbinamento in uso, anche nei keepalive

// EN: Outcome of a connection attempt from the event, not from WiFi.status(): after WiFi.begin() the status stays
//     WL_DISCONNECTED also while the attempt is still running. Not counted: our own disconnections (ASSOC_LEAVE) and the
//     first failure after power on, after which Arduino-ESP32 tries again by itself once (also without automatic reconnection).
// IT: Esito di un tentativo di collegamento dall'evento, non da WiFi.status(): dopo WiFi.begin() lo stato resta
//     WL_DISCONNECTED anche mentre il tentativo e' ancora in corso. Non contati: i nostri scollegamenti (ASSOC_LEAVE) e il
//     primo fallimento dopo l'accensione, dopo il quale Arduino-ESP32 riprova da solo una volta (anche senza ricollegamento automatico).
static volatile uint32_t g_staDiscCount = 0;
static volatile uint8_t  g_staDiscReason = 0;   // last reason, for the bench / ultima causa, per il banco
#ifdef SCOPE
// EN: Reason of the last loss of a paired link (0 = none since power on), for the diagnostics on the display.
// IT: Causa dell'ultima perdita di un collegamento abbinato (0 = nessuna dall'accensione), per la diagnostica sul display.
static volatile uint8_t  g_linkLostReason = 0;
#endif // SCOPE
static bool              g_arduinoRetryDone = false;

// EN: Link up, from the events only: set at the address (GOT_IP), cleared at every disconnection. WiFi.status() is not
//     enough: Arduino-ESP32 leaves it as it was after a disconnection with AUTH_EXPIRE (reason 2), so it can still say
//     WL_CONNECTED with the link already lost. The events arrive in order: the disconnection of an old link comes
//     always before the address of a new one.
// IT: Collegamento attivo, solo dagli eventi: acceso all'indirizzo (GOT_IP), spento a ogni scollegamento. WiFi.status()
//     non basta: Arduino-ESP32 lo lascia com'era dopo uno scollegamento con AUTH_EXPIRE (causa 2), quindi puo' dire
//     ancora WL_CONNECTED con il collegamento gia' perso. Gli eventi arrivano in ordine: lo scollegamento di un
//     collegamento vecchio arriva sempre prima dell'indirizzo di uno nuovo.
static volatile bool     g_linkUp = false;
// EN: Associated, from the events: esp_netif posts GOT_IP while it handles CONNECTED, so a DISCONNECTED already in the
//     queue arrives before that GOT_IP. A late GOT_IP of a link already lost must not turn the link on.
// IT: Associato, dagli eventi: esp_netif manda GOT_IP mentre gestisce CONNECTED, quindi un DISCONNECTED gia' in coda
//     arriva prima di quel GOT_IP. Un GOT_IP in ritardo di un collegamento gia' perso non deve accendere il collegamento.
static volatile bool     g_staAssoc = false;


// EN: The scope leaves the dongle's network after the pairing (link lost): back to the search, the main
//     repeats the same pairing. During the search and the pairing the disconnections are handled by connection_scope().
// IT: Il mirino esce dalla rete del dongle dopo l'abbinamento (collegamento perso): torna alla ricerca, il main
//     ripete lo stesso abbinamento. Durante ricerca e abbinamento gli scollegamenti li gestisce connection_scope().
static void scopeWiFiEvent(arduino_event_id_t event, arduino_event_info_t info) {
  if (event == ARDUINO_EVENT_WIFI_STA_CONNECTED) {
    g_staAssoc = true;
    return;
  }
  if (event == ARDUINO_EVENT_WIFI_STA_GOT_IP) {
    g_linkUp = g_staAssoc;
    return;
  }
  if (event != ARDUINO_EVENT_WIFI_STA_DISCONNECTED) return;
  // EN: First the link, then the state: tryDongle() reads them in the opposite order. / IT: prima il collegamento, poi lo stato: tryDongle() li legge nell'ordine opposto.
  g_staAssoc = false;
  g_linkUp = false;
  const uint8_t reason = info.wifi_sta_disconnected.reason;
  if (reason != WIFI_REASON_ASSOC_LEAVE) {
    g_staDiscReason = reason;
    if (!g_arduinoRetryDone) g_arduinoRetryDone = true;
    else g_staDiscCount = g_staDiscCount + 1;
  }
  if (WirelessScope.link_state >= SCOPE_LINK_STATE::SCOPE_LINK_PAIRED) {
    // EN: Before the state: the display reads it at the change. Our own leave (sleep) is not a loss.
    // IT: Prima dello stato: il display la legge al cambio. La nostra uscita (sleep) non e' una perdita.
    if (reason != WIFI_REASON_ASSOC_LEAVE) g_linkLostReason = reason;
    WirelessScope.link_state = SCOPE_LINK_STATE::SCOPE_LINK_SEARCH;
  }
}

// EN: Our own disconnection, then a short wait: the events of the attempt just closed arrive before the next one.
// IT: Il nostro scollegamento, poi una breve attesa: gli eventi del tentativo appena chiuso arrivano prima del prossimo.
static void scopeDisconnect() {
  WiFi.disconnect();
  vTaskDelay(pdMS_TO_TICKS(50));
}
#endif // SCOPE

// ===================================================================================
// BEGIN: COMMON INITIALIZATION / INIZIALIZZAZIONE COMUNE
// ===================================================================================
void WirelessScope_::begin() {
  #ifdef ANTENNA_SWITCH_GPIO
    // EN: RF switch of the board (Waveshare ESP32-C5-Zero: LOW = onboard antenna, HIGH = IPEX connector). Nobody else
    //     drives it: left floating the switch can pick the wrong path. Set before any radio use (also the channel search).
    //     With ANTENNA_SELECT_GPIO the user chooses without changing the firmware: pin left free = onboard antenna,
    //     pin connected to GND = external antenna (IPEX). Without ANTENNA_SELECT_GPIO: always the onboard antenna.
    // IT: Switch RF della scheda (Waveshare ESP32-C5-Zero: LOW = antenna integrata, HIGH = connettore IPEX). Nessun altro
    //     lo pilota: lasciato flottante lo switch puo' scegliere la via sbagliata. Impostato prima di ogni uso della radio
    //     (anche la ricerca del canale).
    //     Con ANTENNA_SELECT_GPIO l'utente sceglie senza cambiare il firmware: pin lasciato libero = antenna integrata,
    //     pin collegato a GND = antenna esterna (IPEX). Senza ANTENNA_SELECT_GPIO: sempre l'antenna integrata.
    {
      uint32_t external = 0;
      #ifdef ANTENNA_SELECT_GPIO
        gpio_config_t sel = {};
        sel.pin_bit_mask = 1ULL << ANTENNA_SELECT_GPIO;
        sel.mode = GPIO_MODE_INPUT;
        sel.pull_up_en = GPIO_PULLUP_ENABLE;   // free pin -> HIGH / pin libero -> HIGH
        sel.pull_down_en = GPIO_PULLDOWN_DISABLE;
        sel.intr_type = GPIO_INTR_DISABLE;
        gpio_config(&sel);
        esp_rom_delay_us(100);   // the pull-up charges the pin / il pull-up carica il pin
        external = (gpio_get_level((gpio_num_t)ANTENNA_SELECT_GPIO) == 0) ? 1 : 0;
        // EN: Pin on GND: pull-up off, no current through it. / IT: pin a GND: pull-up spento, nessuna corrente.
        if (external) gpio_pullup_dis((gpio_num_t)ANTENNA_SELECT_GPIO);
      #endif // ANTENNA_SELECT_GPIO
      gpio_config_t ant = {};
      ant.pin_bit_mask = 1ULL << ANTENNA_SWITCH_GPIO;
      ant.mode = GPIO_MODE_OUTPUT;
      ant.pull_up_en = GPIO_PULLUP_DISABLE;
      ant.pull_down_en = GPIO_PULLDOWN_DISABLE;
      ant.intr_type = GPIO_INTR_DISABLE;
      gpio_set_level((gpio_num_t)ANTENNA_SWITCH_GPIO, external);   // level first, no glitch / prima il livello, nessun impulso
      gpio_config(&ant);
      gpio_set_level((gpio_num_t)ANTENNA_SWITCH_GPIO, external);
    }
  #endif // ANTENNA_SWITCH_GPIO

  WiFi.persistent(false);   // Wi-Fi settings only in RAM / impostazioni Wi-Fi solo in RAM
  WiFi.setSleep(false);     // also Arduino's saved preference / anche la preferenza memorizzata da Arduino
  link_state = SCOPE_LINK_STATE::SCOPE_LINK_WAIT;

  #ifdef SCOPE_DONGLE
    #ifdef OPENFIRE_AUTO_CHANNEL_WIFI
      channel = findBestChannel();
      if (channel == 0) channel = OPENFIRE_WIFI_CHANNEL;   // nothing listened to / niente ascoltato
    #else
      channel = OPENFIRE_WIFI_CHANNEL;
    #endif // OPENFIRE_AUTO_CHANNEL_WIFI
    bool apOk = false;
    for (uint8_t attempt = 0; attempt < 3 && !apOk; attempt++) {
      if (attempt > 0) vTaskDelay(pdMS_TO_TICKS(200));
      apOk = startAccessPoint(channel);
    }
    if (!apOk && channel != OPENFIRE_WIFI_CHANNEL) {
      vTaskDelay(pdMS_TO_TICKS(200));
      channel = OPENFIRE_WIFI_CHANNEL;
      startAccessPoint(channel);
    }
    scopeVideoInit();
  #endif // SCOPE_DONGLE

  #ifdef SCOPE
    WiFi.mode(WIFI_STA);
    applyRadioSettings(WIFI_IF_STA);
    // EN: No automatic reconnection by Arduino: a reconnection without Confirm would be dropped by the dongle after 2 s.
    //     Every pairing, the first as the next ones, goes through connection_scope().
    // IT: Niente ricollegamento automatico di Arduino: un ricollegamento senza Conferma verrebbe scollegato dal dongle dopo 2 s.
    //     Ogni abbinamento, il primo come i successivi, passa da connection_scope().
    WiFi.setAutoReconnect(false);
    WiFi.disconnect();
    esp_wifi_get_mac(WIFI_IF_STA, mac_local);
    WiFi.onEvent(scopeWiFiEvent, ARDUINO_EVENT_WIFI_STA_DISCONNECTED);
    WiFi.onEvent(scopeWiFiEvent, ARDUINO_EVENT_WIFI_STA_GOT_IP);
    WiFi.onEvent(scopeWiFiEvent, ARDUINO_EVENT_WIFI_STA_CONNECTED);
    // EN: Only the static queue at boot; the RX task starts once paired so Wi-Fi keeps full heap during scan/pairing.
    // IT: Solo la coda statica all'avvio; il task RX parte da abbinati cosi' il Wi-Fi ha tutto lo heap per scansione/abbinamento.
    scopeRxQueueInit();
  #endif // SCOPE
}

// ===================================================================================
// SCOPE DONGLE: CHANNEL SEARCH, ACCESS POINT, PAIRING / DONGLE: RICERCA CANALE, ACCESS POINT, ABBINAMENTO
// ===================================================================================
#ifdef SCOPE_DONGLE

// EN: Vendor element in the dongle's beacons: it stays also when the network is hidden, so a dongle that
//     is searching its channel recognizes the channels already taken by other OpenFIRE dongles.
// IT: Elemento vendor nei beacon del dongle: resta anche quando la rete e' nascosta, cosi' un dongle che
//     cerca il suo canale riconosce i canali gia' presi da altri dongle OpenFIRE.
#define SCOPE_VND_OUI_0   0x4F   // 'O'
#define SCOPE_VND_OUI_1   0x46   // 'F'
#define SCOPE_VND_OUI_2   0x53   // 'S'
#define SCOPE_VND_TYPE    0x01
static const uint8_t g_scopeVendorIe[] = { 0xDD, 4 + 5, SCOPE_VND_OUI_0, SCOPE_VND_OUI_1, SCOPE_VND_OUI_2, SCOPE_VND_TYPE,
                                           'S', 'C', 'O', 'P', 'E' };

// ----------------- channel search / ricerca del canale -----------------
// EN: 3 passes on the 4 channels, alternated, 500 ms per channel (about 6 s in all, under the 10 s the PC daemon
//     waits for a RESCAN): real traffic comes in bursts of seconds, one short listening can fall in a pause.
//     For every channel the cost uses the mean of its passes plus a weight on the worst one (bursts make the video
//     stutter). A channel never really listened to (channel change failed) is left out of the ranking.
// IT: 3 passate alternate sui 4 canali, 500 ms per canale (circa 6 s in tutto, sotto i 10 s che il demone del PC
//     aspetta per un RESCAN): il traffico vero arriva a raffiche di secondi, un solo ascolto breve puo' cadere in una
//     pausa. Per ogni canale il costo usa la media delle sue passate piu' un peso sulla peggiore (le raffiche fanno
//     scattare il video). Un canale mai ascoltato davvero (cambio canale fallito) resta fuori dalla classifica.
#define BEST_CH_RANDOM_WAIT_MS   500   // two dongles plugged in together do not listen at the same time / due dongle inseriti insieme non ascoltano nello stesso momento
#define BEST_CH_SETTLE_MS        10    // after a channel change / dopo un cambio canale
#define BEST_CH_PASSES           3     // passes on the channels, alternated / passate sui canali, alternate
#define BEST_CH_LISTEN_MS        500   // listening per channel and pass / ascolto per canale e passata
// EN: Air time of a frame. 802.11a: exact from the RATE of L-SIG (preamble and SIG 20 us, then OFDM symbols of 4 us
//     with NDBPS bits: 16 of service, the data, 6 of tail). HT/VHT/HE: their L-SIG always says 6 Mbps, so a prudent
//     estimate: preamble of the format and the data at 24 Mbps. Frames with errors count too: often they are wide
//     networks (40/80 MHz) nearby that cover more channels.
// IT: Tempo d'aria di un frame. 802.11a: esatto dal RATE del L-SIG (preambolo e SIG 20 us, poi simboli OFDM da 4 us
//     con NDBPS bit: 16 di servizio, i dati, 6 di coda). HT/VHT/HE: il loro L-SIG dice sempre 6 Mbps, quindi una stima
//     prudente: preambolo del formato e dati a 24 Mbps. Contano anche i frame con errori: spesso sono reti larghe
//     (40/80 MHz) vicine che coprono piu' canali.
#define BEST_CH_GUESS_MBPS       24    // data rate assumed when it is not known / velocita' dei dati ipotizzata quando non e' nota
#define BEST_CH_PRE_LEGACY_US    20
#define BEST_CH_PRE_HT_US        36
#define BEST_CH_PRE_VHT_US       40
#define BEST_CH_PRE_HE_US        52
// EN: Weights of the cost, to be tuned at the bench. / IT: pesi del costo, da regolare al banco.
#define BEST_CH_W_BUSY           1.0f  // per % of busy air / per % di etere occupato
#define BEST_CH_W_PEAK           0.5f  // per % of the worst pass above the mean / per % della passata peggiore sopra la media
#define BEST_CH_W_NOISE          1.0f  // per unit of noise floor above the quietest channel / per unita' di rumore sopra il canale piu' silenzioso
#define BEST_CH_W_RSSI           0.2f  // per dBm of the strongest network above -95 dBm / per dBm della rete piu' forte sopra -95 dBm

typedef struct {
  uint32_t frames;
  uint32_t airUs;      // estimated busy air time / tempo di etere occupato stimato
  int32_t  nfSum;      // noise floor sum / somma del rumore di fondo
  uint32_t nfCount;
  int8_t   rssiMax;    // strongest beacon / beacon piu' forte
  bool     openfire;   // beacon of another OpenFIRE dongle heard / sentito il beacon di un altro dongle OpenFIRE
} BestChMeasure;

static volatile BestChMeasure g_meas;
static volatile bool g_listening = false;

// EN: True if the beacon carries the OpenFIRE scope vendor element. Beacon: 24 bytes of header,
//     12 of fixed fields, then the elements; the last 4 bytes are the FCS.
// IT: Vero se il beacon contiene l'elemento vendor del mirino OpenFIRE. Beacon: 24 byte di intestazione,
//     12 di campi fissi, poi gli elementi; gli ultimi 4 byte sono l'FCS.
static bool beaconHasScopeIe(const uint8_t *p, int len) {
  int i = 24 + 12;
  while (i + 2 <= len) {
    const uint8_t id = p[i];
    const uint8_t l  = p[i + 1];
    if (i + 2 + l > len) break;
    if (id == 0xDD && l >= 4 && p[i + 2] == SCOPE_VND_OUI_0 && p[i + 3] == SCOPE_VND_OUI_1 &&
        p[i + 4] == SCOPE_VND_OUI_2 && p[i + 5] == SCOPE_VND_TYPE) return true;
    i += 2 + l;
  }
  return false;
}

// EN: Data bits per OFDM symbol from the RATE code of L-SIG (6, 9, 12, 18, 24, 36, 48, 54 Mbps); 0 = unknown code.
// IT: Bit di dati per simbolo OFDM dal codice RATE del L-SIG (6, 9, 12, 18, 24, 36, 48, 54 Mbps); 0 = codice sconosciuto.
static uint16_t legacyNdbps(uint8_t rate) {
  switch (rate) {
    case 0x0B: return 24;  case 0x0F: return 36;  case 0x0A: return 48;  case 0x0E: return 72;
    case 0x09: return 96;  case 0x0D: return 144; case 0x08: return 192; case 0x0C: return 216;
    default:   return 0;
  }
}

static uint32_t frameAirUs(const wifi_promiscuous_pkt_t *pkt, uint32_t len) {
  uint32_t preamble = BEST_CH_PRE_LEGACY_US;
#if CONFIG_SOC_WIFI_HE_SUPPORT
  const uint8_t format = pkt->rx_ctrl.cur_bb_format;
  if (format == RX_BB_FORMAT_11A && pkt->rx_ctrl.rx_state == 0) {
    const uint16_t ndbps = legacyNdbps(pkt->rx_ctrl.rate);
    if (ndbps) return BEST_CH_PRE_LEGACY_US + 4 * ((16 + 8 * len + 6 + ndbps - 1) / ndbps);
  }
  if (format == RX_BB_FORMAT_HT) preamble = BEST_CH_PRE_HT_US;
  else if (format == RX_BB_FORMAT_VHT || format == RX_BB_FORMAT_VHT_MU) preamble = BEST_CH_PRE_VHT_US;
  else if (format >= RX_BB_FORMAT_HE_SU && format <= RX_BB_FORMAT_HE_TB) preamble = BEST_CH_PRE_HE_US;
#endif // CONFIG_SOC_WIFI_HE_SUPPORT
  return preamble + (len * 8) / BEST_CH_GUESS_MBPS;
}

static void bestChPromiscuousCb(void *buf, wifi_promiscuous_pkt_type_t type) {
  if (!g_listening) return;
  const wifi_promiscuous_pkt_t *pkt = (const wifi_promiscuous_pkt_t *)buf;
  const uint32_t len = pkt->rx_ctrl.sig_len;

  g_meas.frames = g_meas.frames + 1;
  g_meas.airUs  = g_meas.airUs + frameAirUs(pkt, len);
  g_meas.nfSum  = g_meas.nfSum + pkt->rx_ctrl.noise_floor;
  g_meas.nfCount = g_meas.nfCount + 1;

  // EN: Only a beacon received without errors: a damaged one could show a false element.
  // IT: Solo un beacon ricevuto senza errori: uno danneggiato potrebbe mostrare un elemento falso.
  if (type == WIFI_PKT_MGMT && pkt->rx_ctrl.rx_state == 0 && len > 4 && pkt->payload[0] == 0x80) {   // beacon
    if (pkt->rx_ctrl.rssi > g_meas.rssiMax) g_meas.rssiMax = pkt->rx_ctrl.rssi;
    if (!g_meas.openfire && beaconHasScopeIe(pkt->payload, (int)len - 4)) g_meas.openfire = true;
  }
}

// EN: Returns the freest channel, or 0 when no channel could be listened to (the caller keeps its channel).
// IT: Restituisce il canale piu' libero, o 0 se nessun canale si e' potuto ascoltare (chi chiama tiene il suo canale).
uint8_t WirelessScope_::findBestChannel(uint8_t skipMask) {
  link_state = SCOPE_LINK_STATE::SCOPE_LINK_WAIT;
  vTaskDelay(pdMS_TO_TICKS(esp_random() % (BEST_CH_RANDOM_WAIT_MS + 1)));

  WiFi.mode(WIFI_STA);
  applyRadioSettings(WIFI_IF_STA);
  WiFi.disconnect();

  // EN: Per channel: the sums of all its valid passes, and the busy air of each pass.
  // IT: Per canale: le somme di tutte le sue passate valide, e l'etere occupato di ogni passata.
  BestChMeasure meas[OPENFIRE_SCOPE_N_CHANNELS] = {};
  float   busy[OPENFIRE_SCOPE_N_CHANNELS][BEST_CH_PASSES] = {};
  uint8_t valid[OPENFIRE_SCOPE_N_CHANNELS] = {};
  for (uint8_t i = 0; i < OPENFIRE_SCOPE_N_CHANNELS; i++) meas[i].rssiMax = -128;

  wifi_promiscuous_filter_t filter = {};
  filter.filter_mask = WIFI_PROMIS_FILTER_MASK_MGMT | WIFI_PROMIS_FILTER_MASK_CTRL | WIFI_PROMIS_FILTER_MASK_DATA |
                       WIFI_PROMIS_FILTER_MASK_MISC | WIFI_PROMIS_FILTER_MASK_FCSFAIL;
  wifi_promiscuous_filter_t ctrlFilter = {};
  ctrlFilter.filter_mask = WIFI_PROMIS_CTRL_FILTER_MASK_ALL;
  esp_wifi_set_promiscuous_filter(&filter);
  esp_wifi_set_promiscuous_ctrl_filter(&ctrlFilter);
  esp_wifi_set_promiscuous_rx_cb(&bestChPromiscuousCb);
  // EN: Without listening no measure is valid. / IT: senza ascolto nessuna misura e' valida.
  const bool listenOk = (esp_wifi_set_promiscuous(true) == ESP_OK);

  for (uint8_t pass = 0; pass < BEST_CH_PASSES && listenOk; pass++) {
    for (uint8_t i = 0; i < OPENFIRE_SCOPE_N_CHANNELS; i++) {
      if (skipMask & (1 << i)) continue;
      // EN: The measure counts only if the radio is really on that channel. / IT: la misura conta solo se la radio e' davvero su quel canale.
      bool onChannel = (esp_wifi_set_channel(g_scopeChannels[i], WIFI_SECOND_CHAN_NONE) == ESP_OK);
      vTaskDelay(pdMS_TO_TICKS(BEST_CH_SETTLE_MS));
      uint8_t primary = 0;
      wifi_second_chan_t second;
      if (onChannel) onChannel = (esp_wifi_get_channel(&primary, &second) == ESP_OK && primary == g_scopeChannels[i]);
      if (!onChannel) continue;

      g_meas.frames = 0; g_meas.airUs = 0; g_meas.nfSum = 0; g_meas.nfCount = 0;
      g_meas.rssiMax = -128; g_meas.openfire = false;
      g_listening = true;
      vTaskDelay(pdMS_TO_TICKS(BEST_CH_LISTEN_MS));
      g_listening = false;
      BestChMeasure m;
      memcpy(&m, (const void *)&g_meas, sizeof(BestChMeasure));

      busy[i][valid[i]] = 100.0f * m.airUs / (BEST_CH_LISTEN_MS * 1000.0f);
      valid[i]++;
      meas[i].frames  += m.frames;
      meas[i].airUs   += m.airUs;
      meas[i].nfSum   += m.nfSum;
      meas[i].nfCount += m.nfCount;
      if (m.rssiMax > meas[i].rssiMax) meas[i].rssiMax = m.rssiMax;
      if (m.openfire) meas[i].openfire = true;
    }
  }

  esp_wifi_set_promiscuous(false);
  esp_wifi_set_promiscuous_rx_cb(NULL);
  vTaskDelay(pdMS_TO_TICKS(20));   // a callback still running ends / una callback ancora in corso termina

  // EN: Quietest noise floor among the channels heard: the noise of a channel is counted above it.
  // IT: Rumore di fondo piu' basso tra i canali ascoltati: il rumore di un canale si conta sopra questo.
  float nfMin = 0.0f;
  bool nfMinSet = false;
  for (uint8_t i = 0; i < OPENFIRE_SCOPE_N_CHANNELS; i++) {
    if (!valid[i] || meas[i].nfCount == 0) continue;
    const float nf = (float)meas[i].nfSum / meas[i].nfCount;
    if (!nfMinSet || nf < nfMin) { nfMin = nf; nfMinSet = true; }
  }

  // EN: Two rounds: first without the channels of other OpenFIRE dongles, then (if all are taken) with them.
  //     Only channels with at least one valid pass.
  // IT: Due giri: prima senza i canali di altri dongle OpenFIRE, poi (se sono tutti presi) anche con quelli.
  //     Solo canali con almeno una passata valida.
  for (uint8_t round = 0; round < 2; round++) {
    int8_t best = -1;
    float bestCost = 0.0f;
    for (uint8_t i = 0; i < OPENFIRE_SCOPE_N_CHANNELS; i++) {
      if (!valid[i]) continue;
      if (round == 0 && meas[i].openfire) continue;
      float mean = 0.0f, peak = 0.0f;
      for (uint8_t p = 0; p < valid[i]; p++) {
        mean += busy[i][p];
        if (busy[i][p] > peak) peak = busy[i][p];
      }
      mean /= valid[i];
      float cost = BEST_CH_W_BUSY * mean + BEST_CH_W_PEAK * (peak - mean);
      if (meas[i].nfCount) cost += BEST_CH_W_NOISE * ((float)meas[i].nfSum / meas[i].nfCount - nfMin);
      if (meas[i].rssiMax > -95) cost += BEST_CH_W_RSSI * (meas[i].rssiMax + 95);
      if (best < 0 || cost < bestCost) { best = i; bestCost = cost; }
    }
    if (best >= 0) return g_scopeChannels[best];
  }
  return 0;   // no channel listened to, or every channel skipped / nessun canale ascoltato, o tutti i canali esclusi
}

// ----------------- access point / access point -----------------

// EN: Station on the access point (one at most): present, connected without a valid Confirm yet (2 s check), MAC, AID.
// IT: Stazione sull'access point (al massimo una): presente, collegata senza ancora una Conferma valida (controllo dei 2 s), MAC, AID.
static volatile bool     g_staPresent = false;
static volatile bool     g_staConnected = false;
static volatile uint32_t g_staConnMs = 0;
static volatile uint16_t g_staAid = 0;
static uint8_t           g_staMac[6];
// EN: +1 at every association: a station that arrives while the OKs go out is not taken for the one that sent the Confirm.
// IT: +1 a ogni associazione: una stazione che arriva mentre partono gli OK non si scambia per quella che ha mandato la Conferma.
static volatile uint32_t g_staGen = 0;
static bool g_eventRegistered = false;

// EN: Pairing, in RAM only.
//     Candidate: Confirm accepted and OK sent, waiting for the first keepalive (the scope has read the OK).
//     Bound: MAC of the scope and player fixed until the restart of the dongle: link_state stays PAIRED (Pn to the PC).
//     Active: the bound scope is on the access point with a valid Confirm: only then the video goes out.
// IT: Abbinamento, solo in RAM.
//     Candidato: Conferma accettata e OK inviato, aspetta il primo keepalive (il mirino ha letto l'OK).
//     Legato: MAC del mirino e giocatore fissi fino al riavvio del dongle: link_state resta PAIRED (Pn al PC).
//     Attivo: il mirino legato e' sull'access point con una Conferma valida: solo allora parte il video.
static volatile bool     g_candidate = false;
static uint8_t           g_candMac[6];
static uint32_t          g_candOkMs = 0;
static volatile bool     g_bound = false;
static uint8_t           g_boundMac[6];
static volatile bool     g_peerActive = false;
static uint32_t          g_nonce = 0;          // nonce of the Confirm in use / numero casuale della Conferma in uso
static bool              g_pairOpen = false;   // pairing port open / porta dell'abbinamento aperta
static bool              g_apHidePending = false;   // bound, but the network not yet hidden / legato, ma la rete non ancora nascosta
static uint32_t          g_apHideTryMs = 0;         // last try to hide it / ultimo tentativo di nasconderla
#define SCOPE_AP_HIDE_RETRY_MS      1000            // one try per second at most / al massimo un tentativo al secondo
// EN: The restart of the access point may end after esp_wifi_set_config() returns: its settings are checked again
//     at the start of the access point (event) and, separately, 1 s after the reconfiguration. Two separate requests:
//     the event never cancels the check already planned.
// IT: Il riavvio dell'access point puo' finire dopo il ritorno di esp_wifi_set_config(): le sue impostazioni si
//     ricontrollano all'avvio dell'access point (evento) e, a parte, 1 s dopo la riconfigurazione. Due richieste
//     separate: l'evento non cancella mai il controllo gia' programmato.
#define SCOPE_AP_RESTORE_AGAIN_MS   1000
static volatile bool     g_apRestoreNow = false;     // AP_START seen / AP_START visto
static volatile bool     g_apRestoreLater = false;   // check 1 s after the reconfiguration / controllo 1 s dopo la riconfigurazione
static volatile uint32_t g_apRestoreLaterMs = 0;
static void apRestoreLater() {
  g_apRestoreLaterMs = millis() + SCOPE_AP_RESTORE_AGAIN_MS;
  g_apRestoreLater = true;
}

static const uint16_t SCOPE_PROTOCOLS_5G = WIFI_PROTOCOL_11A | WIFI_PROTOCOL_11N | WIFI_PROTOCOL_11AC | WIFI_PROTOCOL_11AX;

// EN: Settings of the access point that a restart of it may lose: read, and set again only if different.
// IT: Impostazioni dell'access point che un suo riavvio puo' perdere: lette, e reimpostate solo se diverse.
static void restoreApSettings() {
  uint16_t sec = 0;
  if (esp_wifi_get_inactive_time(WIFI_IF_AP, &sec) != ESP_OK || sec != OPENFIRE_SCOPE_AP_INACTIVE_S)
    esp_wifi_set_inactive_time(WIFI_IF_AP, OPENFIRE_SCOPE_AP_INACTIVE_S);

  wifi_protocols_t protocols = {};
  if (esp_wifi_get_protocols(WIFI_IF_AP, &protocols) != ESP_OK || protocols.ghz_5g != SCOPE_PROTOCOLS_5G) {
    protocols.ghz_5g = SCOPE_PROTOCOLS_5G;
    esp_wifi_set_protocols(WIFI_IF_AP, &protocols);
  }

  wifi_bandwidths_t bandwidths = {};
  if (esp_wifi_get_bandwidths(WIFI_IF_AP, &bandwidths) != ESP_OK || bandwidths.ghz_5g != WIFI_BW20) {
    bandwidths.ghz_5g = WIFI_BW20;
    esp_wifi_set_bandwidths(WIFI_IF_AP, &bandwidths);
  }

  int8_t power = 0;
  if (esp_wifi_get_max_tx_power(&power) != ESP_OK || power != OPENFIRE_WIFI_POWER) esp_wifi_set_max_tx_power(OPENFIRE_WIFI_POWER);

  wifi_ps_type_t ps;
  if (esp_wifi_get_ps(&ps) != ESP_OK || ps != WIFI_PS_NONE) esp_wifi_set_ps(WIFI_PS_NONE);

  // EN: The vendor element cannot be read back: set again. / IT: l'elemento vendor non si puo' rileggere: reimpostato.
  esp_wifi_set_vendor_ie(false, WIFI_VND_IE_TYPE_BEACON, WIFI_VND_IE_ID_0, NULL);
  esp_wifi_set_vendor_ie(true, WIFI_VND_IE_TYPE_BEACON, WIFI_VND_IE_ID_0, g_scopeVendorIe);
}

// EN: The bound dongle takes the name made from the MAC of its scope and hides the network, in one reconfiguration.
//     ESP-IDF applies it by restarting the access point: the scope is disconnected first, on purpose, and comes back
//     straight with name, BSSID and channel known. A hidden network does not answer the generic searches of the
//     other scopes, but it answers the directed one of its scope.
// IT: Il dongle legato prende il nome ricavato dal MAC del suo mirino e nasconde la rete, in una sola riconfigurazione.
//     ESP-IDF la applica riavviando l'access point: il mirino viene prima scollegato, apposta, e rientra subito
//     con nome, BSSID e canale noti. Una rete nascosta non risponde alle ricerche generiche degli altri mirini,
//     ma risponde a quella mirata del suo mirino.
//     The scope is always disconnected, also if the reconfiguration fails: it comes back to the visible network (it
//     searches its BSSID also with OPENFIRE_SCOPE_SSID) and the dongle, already bound, accepts only it. False = to be
//     tried again with no station on the access point.
// IT: Il mirino viene sempre scollegato, anche se la riconfigurazione fallisce: rientra nella rete visibile (cerca il
//     suo BSSID anche con OPENFIRE_SCOPE_SSID) e il dongle, gia' legato, accetta solo lui. False = da ritentare senza
//     stazioni sull'access point.
static bool setApBound(const uint8_t *scopeMac) {
  esp_wifi_deauth_sta(0);   // every station / ogni stazione
  wifi_config_t cfg = {};
  if (esp_wifi_get_config(WIFI_IF_AP, &cfg) != ESP_OK) return false;
  char ssid[OPENFIRE_SCOPE_SSID_SIZE];
  scopeBoundSsid(ssid, scopeMac);
  const size_t len = strlen(ssid);
  memset(cfg.ap.ssid, 0, sizeof(cfg.ap.ssid));
  memcpy(cfg.ap.ssid, ssid, len);
  cfg.ap.ssid_len = (uint8_t)len;
  cfg.ap.ssid_hidden = 1;
  cfg.ap.authmode = WIFI_AUTH_OPEN;
  cfg.ap.max_connection = 1;
  const bool ok = (esp_wifi_set_config(WIFI_IF_AP, &cfg) == ESP_OK);
  restoreApSettings();
  apRestoreLater();
  return ok;
}

static void scopeDongleWiFiEvent(arduino_event_id_t event, arduino_event_info_t info) {
  switch (event) {
    case ARDUINO_EVENT_WIFI_AP_STACONNECTED:
      memcpy(g_staMac, info.wifi_ap_staconnected.mac, 6);
      g_staAid = info.wifi_ap_staconnected.aid;
      g_staConnMs = millis();
      g_staGen = g_staGen + 1;
      // EN: Also the bound scope coming back: video only after its new Confirm. / IT: anche il mirino legato che rientra: video solo dopo la sua nuova Conferma.
      g_peerActive = false;
      g_staPresent = true;
      // EN: Bound dongle: any other MAC goes out at once, without waiting for its Confirm.
      // IT: Dongle legato: qualsiasi altro MAC esce subito, senza aspettare la sua Conferma.
      if (g_bound && memcmp(g_staMac, g_boundMac, 6) != 0) {
        g_staConnected = false;
        esp_wifi_deauth_sta(g_staAid);
      } else {
        g_staConnected = true;
      }
      break;
    case ARDUINO_EVENT_WIFI_AP_STADISCONNECTED:
      g_staConnected = false;
      g_staPresent = false;
      g_peerActive = false;
      // EN: A candidate that leaves before its first keepalive: the dongle stays free and visible.
      //     Bound: the pair stays as it is, the dongle waits only for its scope.
      // IT: Un candidato che esce prima del suo primo keepalive: il dongle resta libero e visibile.
      //     Legato: la coppia resta com'e', il dongle aspetta solo il suo mirino.
      g_candidate = false;
      break;
    case ARDUINO_EVENT_WIFI_AP_START:
      // EN: At every start of the access point (also free: the vendor element is needed by the channel search of the
      //     other dongles): its settings at once, in the main loop.
      // IT: A ogni avvio dell'access point (anche libero: l'elemento vendor serve alla ricerca del canale degli altri
      //     dongle): le sue impostazioni subito, nel loop del main.
      g_apRestoreNow = true;
      break;
    default:
      break;
  }
}

bool WirelessScope_::startAccessPoint(uint8_t ch) {
  // EN: Register events and clear station/UDP state BEFORE starting the AP so a scope connecting immediately is never
  //     missed and a RESCAN (AP -> STA -> AP) always reopens the pairing socket on the new AP netif.
  // IT: Registra gli eventi e azzera stato stazione/UDP PRIMA di avviare l'AP cosi' un mirino che si collega subito
  //     non viene mai perso e un RESCAN (AP -> STA -> AP) riapre sempre il socket di abbinamento sul nuovo netif AP.
  if (!g_eventRegistered) {
    WiFi.onEvent(scopeDongleWiFiEvent);
    g_eventRegistered = true;
  }
  if (g_pairOpen) {
    udp_pair.stop();
    g_pairOpen = false;
  }
  g_staConnected = false;   // new access point: no station yet / access point nuovo: ancora nessuna stazione
  g_staPresent = false;
  g_peerActive = false;
  g_candidate = false;

  WiFi.mode(WIFI_AP);
  applyRadioSettings(WIFI_IF_AP);
  WiFi.softAPConfig(IPAddress(OPENFIRE_SCOPE_DONGLE_IP), IPAddress(OPENFIRE_SCOPE_DONGLE_IP), IPAddress(OPENFIRE_SCOPE_NETMASK));
  if (!WiFi.softAP(OPENFIRE_SCOPE_SSID, NULL, ch, 0, 1)) return false;

  // EN: Values forced on the driver too: open network, visible, one station only, channel of the pair.
  // IT: Valori forzati anche sul driver: rete aperta, visibile, una sola stazione, canale della coppia.
  wifi_config_t cfg = {};
  esp_wifi_get_config(WIFI_IF_AP, &cfg);
  cfg.ap.channel = ch;
  cfg.ap.authmode = WIFI_AUTH_OPEN;
  cfg.ap.ssid_hidden = 0;
  cfg.ap.max_connection = 1;
  esp_wifi_set_config(WIFI_IF_AP, &cfg);

  // EN: The scope sends a keepalive every second, also during the video: 10 s without it (scope switched off without
  //     leaving) and the driver removes the station. The pair stays, only the place on the access point is freed.
  // IT: Il mirino manda un keepalive ogni secondo, anche durante il video: 10 s senza (mirino spento senza
  //     uscire) e il driver toglie la stazione. La coppia resta, si libera solo il posto sull'access point.
  esp_wifi_set_inactive_time(WIFI_IF_AP, OPENFIRE_SCOPE_AP_INACTIVE_S);

  esp_wifi_set_vendor_ie(false, WIFI_VND_IE_TYPE_BEACON, WIFI_VND_IE_ID_0, NULL);   // also after a RESCAN / anche dopo un RESCAN
  esp_wifi_set_vendor_ie(true, WIFI_VND_IE_TYPE_BEACON, WIFI_VND_IE_ID_0, g_scopeVendorIe);
  apRestoreLater();   // the reconfiguration above restarts the access point too / anche la riconfigurazione qui sopra riavvia l'access point

  esp_wifi_get_mac(WIFI_IF_AP, mac_local);
  channel = ch;
  link_state = SCOPE_LINK_STATE::SCOPE_LINK_SEARCH;   // free / libero
  return true;
}

// ----------------- pairing / abbinamento -----------------
// EN: OK 3 times to the sender of the Confirm just read: same nonce and player. OK_BOUND from a bound dongle: the
//     scope knows that the pair is fixed also when the network could not be hidden (it stays visible).
// IT: OK 3 volte al mittente della Conferma appena letta: stesso numero casuale e giocatore. OK_BOUND da un dongle
//     legato: il mirino sa che la coppia e' fissa anche quando la rete non si e' potuta nascondere (resta visibile).
void WirelessScope_::pairReply(Scope_Pair_Msg msg, bool bound) {
  const IPAddress ip = udp_pair.remoteIP();
  const uint16_t port = udp_pair.remotePort();
  ip_peer = ip;
  msg.type = bound ? SCOPE_PAIR_MSG::SCOPE_PAIR_OK_BOUND : SCOPE_PAIR_MSG::SCOPE_PAIR_OK;
  for (uint8_t i = 0; i < OPENFIRE_SCOPE_OK_REPEAT; i++) {
    if (i > 0) vTaskDelay(pdMS_TO_TICKS(OPENFIRE_SCOPE_OK_INTERVAL_MS));
    udp_pair.beginPacket(ip, port);
    udp_pair.write((const uint8_t *)&msg, sizeof(msg));
    udp_pair.endPacket();
  }
}

// EN: One step, not blocking. The pairing port stays open: the keepalives of the scope arrive there every second.
// IT: Un passo, non bloccante. La porta dell'abbinamento resta aperta: i keepalive del mirino arrivano li' ogni secondo.
void WirelessScope_::pairStep() {
  // EN: Recovery if the access point failed to open at boot or after a RESCAN: retry on the chosen channel every 2 s.
  // IT: Recupero se l'access point non si e' aperto all'avvio o dopo un RESCAN: riprova sul canale scelto ogni 2 s.
  if (link_state == SCOPE_LINK_STATE::SCOPE_LINK_WAIT) {
    static uint32_t lastApTryMs = 0;
    if ((uint32_t)(millis() - lastApTryMs) >= 2000) {
      lastApTryMs = millis();
      if (channel == 0) channel = OPENFIRE_WIFI_CHANNEL;
      startAccessPoint(channel);
    }
    return;
  }

  if (!g_pairOpen) g_pairOpen = udp_pair.begin(OPENFIRE_SCOPE_PAIR_PORT);
  scopeVideoEnsure();   // task of the video, if at the start there was no memory for it / task del video, se all'avvio non c'era memoria per lui

  // EN: Times read with sign: an event that writes its time just after millis() gives a small negative difference,
  //     not a huge one (that would remove a station just connected).
  // IT: Tempi letti con segno: un evento che scrive il suo tempo subito dopo millis() da' una piccola differenza
  //     negativa, non enorme (che toglierebbe una stazione appena collegata).
  // EN: Connected without a Confirm for 2 s: the station is disconnected and the place is free again.
  // IT: Collegato senza Conferma da 2 s: la stazione viene scollegata e il posto torna libero.
  if (g_staConnected && (int32_t)(millis() - g_staConnMs) > OPENFIRE_SCOPE_DONGLE_CONFIRM_MS) {
    g_staConnected = false;
    esp_wifi_deauth_sta(g_staAid);
  }

  // EN: Candidate without its first keepalive for 3 s (OK never read, or scope gone without leaving): removed, the dongle stays free.
  // IT: Candidato senza il suo primo keepalive da 3 s (OK mai letto, o mirino sparito senza uscire): tolto, il dongle resta libero.
  if (g_candidate && (int32_t)(millis() - g_candOkMs) > OPENFIRE_SCOPE_CANDIDATE_MS) {
    g_candidate = false;
    esp_wifi_deauth_sta(g_staAid);
  }

  // EN: Settings of the access point checked again after its restart. / IT: impostazioni dell'access point ricontrollate dopo il suo riavvio.
  if (g_apRestoreNow) {
    g_apRestoreNow = false;
    restoreApSettings();
  }
  if (g_apRestoreLater && (int32_t)(millis() - g_apRestoreLaterMs) >= 0) {
    g_apRestoreLater = false;
    restoreApSettings();
  }

  // EN: Bound but the network not hidden (reconfiguration failed): tried again only with no station, so the bound
  //     scope, if it came back meanwhile on the visible network, is never disconnected for it. One try per second at
  //     most: a reconfiguration that keeps failing does not take the CPU of the main loop.
  // IT: Legato ma rete non nascosta (riconfigurazione fallita): si ritenta solo senza stazioni, cosi' il mirino legato,
  //     se nel frattempo e' rientrato nella rete visibile, non viene mai scollegato per questo. Al massimo un tentativo
  //     al secondo: una riconfigurazione che continua a fallire non prende la CPU del loop.
  if (g_apHidePending && !g_staPresent && (int32_t)(millis() - g_apHideTryMs) >= SCOPE_AP_HIDE_RETRY_MS) {
    g_apHideTryMs = millis();
    g_apHidePending = !setApBound(g_boundMac);
  }

  // EN: Association at the reading of the packet: every decision below is checked against it, also after the waits
  //     (queue mutex, OKs), so a Confirm of an old association never activates a new one.
  // IT: Associazione alla lettura del pacchetto: ogni decisione qui sotto si controlla su di lei, anche dopo le attese
  //     (mutex della coda, OK), cosi' una Conferma di un'associazione vecchia non attiva mai una nuova.
  const uint32_t gen = g_staGen;

  // EN: A packet of another length is thrown away: left unread it would stop every next parsePacket().
  // IT: Un pacchetto di altra lunghezza si butta: lasciato non letto fermerebbe ogni parsePacket() successivo.
  const int pairLen = udp_pair.parsePacket();
  if (pairLen <= 0) return;
  if (pairLen != (int)sizeof(Scope_Pair_Msg)) { udp_pair.clear(); return; }
  Scope_Pair_Msg msg;
  udp_pair.read((uint8_t *)&msg, sizeof(msg));
  // EN: Only from the station on the access point (one at most, so its MAC is the one of the event).
  // IT: Solo dalla stazione sull'access point (al massimo una, quindi il suo MAC e' quello dell'evento).
  if (!g_staPresent || msg.marker != OPENFIRE_SCOPE_PAIR_MARKER || msg.version != OPENFIRE_SCOPE_PAIR_VERSION ||
      msg.player < 1 || msg.player > 4) return;

  if (msg.type == SCOPE_PAIR_MSG::SCOPE_PAIR_CONFIRM) {
    if (g_bound) {
      // EN: Bound: only the same MAC (checked at the connection) and the same player. A different player is refused
      //     at once, without OK: the scope moves on, the pair of the dongle stays as it is.
      // IT: Legato: solo lo stesso MAC (controllato al collegamento) e lo stesso giocatore. Un giocatore diverso si rifiuta
      //     subito, senza OK: il mirino passa oltre, la coppia del dongle resta com'e'.
      if (g_staGen != gen) return;   // Confirm of an association already gone / Conferma di un'associazione gia' finita
      if (msg.player != player || memcmp(g_staMac, g_boundMac, 6) != 0) {
        g_staConnected = false;
        esp_wifi_deauth_sta(g_staAid);
        return;
      }
      // EN: A new nonce (the scope comes back, also after its restart): the old slices are thrown away before the video.
      //     The same nonce again: only the OK again.
      // IT: Un numero casuale nuovo (il mirino rientra, anche dopo il suo riavvio): le fasce vecchie si buttano prima del video.
      //     Lo stesso numero di nuovo: solo di nuovo l'OK.
      if (!g_peerActive || msg.nonce != g_nonce) videoFlush();
      if (g_staGen != gen) return;   // new association during the flush: it waits for its own Confirm / associazione nuova durante lo svuotamento: aspetta la sua Conferma
      g_nonce = msg.nonce;
      g_staConnected = false;   // no more 2 s check / niente piu' controllo dei 2 s
      pairReply(msg, true);
      // EN: Active only if the same association is still there: the scope may have left, or come back again, during the OKs.
      // IT: Attivo solo se c'e' ancora la stessa associazione: il mirino puo' essere uscito, o rientrato di nuovo, durante gli OK.
      g_peerActive = (g_staPresent && g_staGen == gen);
      return;
    }

    if (g_candidate) {
      // EN: The same pairing again (all the OKs lost): the OK again. / IT: lo stesso abbinamento di nuovo (OK tutti persi): di nuovo l'OK.
      if (msg.nonce == g_nonce && msg.player == player) {
        pairReply(msg, false);
        g_candOkMs = millis();
      }
      return;
    }

    // EN: Free: the first valid Confirm of the station waiting for it wins; a Confirm still in the buffer when the 2 s
    //     check has just removed the station is ignored.
    // IT: Libero: vince la prima Conferma valida della stazione che la aspetta; una Conferma ancora nel buffer quando il
    //     controllo dei 2 s ha appena tolto la stazione viene ignorata.
    if (!g_staConnected || g_staGen != gen) return;
    g_staConnected = false;
    memcpy(g_candMac, g_staMac, 6);
    memcpy(mac_peer, g_staMac, 6);
    player = msg.player;
    g_nonce = msg.nonce;
    pairReply(msg, false);
    g_candOkMs = millis();
    // EN: Candidate only if the same association is still there: a scope that left during the OKs, replaced by
    //     another station, is not kept (the new one waits for its own Confirm, with the 2 s check).
    // IT: Candidato solo se c'e' ancora la stessa associazione: un mirino uscito durante gli OK, sostituito da un'altra
    //     stazione, non si tiene (la nuova aspetta la sua Conferma, con il controllo dei 2 s).
    g_candidate = (g_staPresent && g_staGen == gen);
    return;
  }

  if (msg.type == SCOPE_PAIR_MSG::SCOPE_PAIR_KEEPALIVE) {
    // EN: First keepalive of the candidate: the scope has read the OK. From here MAC and player are fixed until the
    //     restart of the dongle. The other keepalives only keep the station alive for the driver.
    // IT: Primo keepalive del candidato: il mirino ha letto l'OK. Da qui MAC e giocatore sono fissi fino al riavvio
    //     del dongle. Gli altri keepalive tengono solo viva la stazione per il driver.
    if (g_candidate && !g_bound && msg.nonce == g_nonce && msg.player == player && memcmp(g_staMac, g_candMac, 6) == 0) {
      memcpy(g_boundMac, g_candMac, 6);
      g_bound = true;
      g_candidate = false;
      link_state = SCOPE_LINK_STATE::SCOPE_LINK_PAIRED;   // Pn to the PC from now on / Pn al PC da qui in poi
      g_apHideTryMs = millis();
      g_apHidePending = !setApBound(g_boundMac);
    }
  }
}

bool WirelessScope_::connection_scope_dongle() {
  const uint8_t state0 = link_state;
  while (!g_peerActive) {
    // EN: RESCAN from the PC (only while free): the main does the new channel search.
    // IT: RESCAN dal PC (solo da libero): la nuova ricerca del canale la fa il main.
    if (rescan_request) return false;
    // EN: Just bound (free -> Pn): back to the main to show it, the main calls again while the scope is not active.
    // IT: Appena legato (libero -> Pn): si torna al main per mostrarlo, il main richiama finche' il mirino non e' attivo.
    if (link_state != state0) return false;
    pairStep();
    vTaskDelay(pdMS_TO_TICKS(1));
  }
  return true;
}

bool WirelessScope_::peerActive() { return g_peerActive; }

void WirelessScope_::pairService() { pairStep(); }

// ----------------- RESCAN from the PC / RESCAN dal PC -----------------
// EN: Only while free: never bound, never with a candidate. / IT: solo da libero: mai legato, mai con un candidato.
// EN: After a RESCAN without any valid measure (the channel stayed the same) the next ones are refused for 30 s: the
//     daemon would ask again at once for the same conflict and the free dongle would keep closing its access point.
// IT: Dopo un RESCAN senza nessuna misura valida (il canale e' rimasto lo stesso) i successivi si rifiutano per 30 s:
//     il demone chiederebbe subito di nuovo per lo stesso conflitto e il dongle libero continuerebbe a chiudere l'AP.
#define SCOPE_RESCAN_PAUSE_MS   30000
static bool     g_rescanPaused = false;
static uint32_t g_rescanPauseMs = 0;

bool WirelessScope_::requestRescan(uint8_t skipMask) {
  if (link_state != SCOPE_LINK_STATE::SCOPE_LINK_SEARCH || g_bound || g_candidate) return false;
  if (g_rescanPaused && (int32_t)(millis() - g_rescanPauseMs) < SCOPE_RESCAN_PAUSE_MS) return false;
  g_rescanPaused = false;
  rescan_skip_mask = skipMask;
  rescan_request = true;
  return true;
}

bool WirelessScope_::rescanChannel() {
  rescan_request = false;
  if (link_state != SCOPE_LINK_STATE::SCOPE_LINK_SEARCH || g_bound || g_candidate) return false;   // a scope paired in the meantime / un mirino si e' abbinato nel frattempo
  // EN: WAIT meanwhile: WHOAMI answers BOOT. No valid measure: the channel stays the one it had.
  // IT: Intanto WAIT: WHOAMI risponde BOOT. Nessuna misura valida: il canale resta quello che aveva.
  const uint8_t best = findBestChannel(rescan_skip_mask);
  if (best != 0) channel = best;
  else { g_rescanPaused = true; g_rescanPauseMs = millis(); }
  const bool ok = startAccessPoint(channel);
  rescan_count = rescan_count + 1;
  return ok;
}

// ----------------- video: queue and transmission / video: coda e trasmissione -----------------
// EN: The USB task puts the packets of the PC in the queue, the video task passes them to the Wi-Fi one at a time.
//     A newer frame replaces a backlog. Let a short tail finish first to preserve the preceding frame.
//     The session and bit 3 are written when the packet enters the queue,
//     so after a START a slice of the old session never gets the new number.
// IT: Il task della USB mette in coda i pacchetti del PC, il task del video li passa al Wi-Fi uno alla volta.
//     Un frame nuovo sostituisce un arretrato. Si lasciano inviare le ultime fasce se ne restano poche, per completare il frame precedente.
//     Sessione e bit 3 si scrivono quando il pacchetto entra in coda,
//     cosi' dopo uno START una fascia della sessione vecchia non riceve mai il numero nuovo.
typedef struct {
  uint16_t len;
  uint8_t  data[OPENFIRE_SCOPE_VIDEO_MAX_PACKET];
} ScopeVideoSlot;

static constexpr uint8_t VideoTailSlices = 4;  // 6 ms of pacing at 1.5 ms per slice / 6 ms con fasce distanziate di 1,5 ms
static ScopeVideoSlot     g_vq[OPENFIRE_SCOPE_DONGLE_QUEUE];
static uint8_t            g_vqHead = 0;
static uint8_t            g_vqCount = 0;
static uint16_t           g_vqLastFrame = 0;          // frame of the last slice queued / frame dell'ultima fascia in coda
static SemaphoreHandle_t  g_vqMutex = NULL;
static TaskHandle_t       g_videoTask = NULL;

static volatile uint32_t  g_lastVideoMs = 0;          // last video packet from the PC / ultimo pacchetto video dal PC
static volatile uint32_t  g_lastPauseMs = 0;          // last PAUSE from the PC / ultima PAUSE dal PC
static volatile bool      g_pauseSeen = false;
static volatile bool      g_sessionFlagPending = false;   // START received, first video not yet / START ricevuto, primo video non ancora
static volatile uint32_t  g_sessionVideoMs = 0;       // first video of the session / primo video della sessione
static volatile uint16_t  g_lastFrameSent = 0;

static inline uint16_t videoFrame(const uint8_t *p) {
  return (uint16_t)p[SCOPE_VIDEO_B_FRAME] | ((uint16_t)p[SCOPE_VIDEO_B_FRAME + 1] << 8);
}
// EN: a more recent than b: 16 bit difference read with sign. / IT: a piu' recente di b: differenza a 16 bit letta con segno.
static inline bool videoFrameNewer(uint16_t a, uint16_t b) { return (int16_t)(a - b) > 0; }

static inline uint8_t videoFlags(uint8_t flags) {
  // EN: Version and the flags of the PC, bit 3 only in the first second of video of the session.
  // IT: Versione e flag del PC, bit 3 solo nel primo secondo di video della sessione.
  flags &= (uint8_t)~OPENFIRE_SCOPE_VIDEO_FLAG_SESSION;
  if (!g_sessionFlagPending && (millis() - g_sessionVideoMs < OPENFIRE_SCOPE_SESSION_FLAG_MS)) flags |= OPENFIRE_SCOPE_VIDEO_FLAG_SESSION;
  return flags;
}

bool WirelessScope_::videoPush(const uint8_t *pkt, uint16_t len) {
  if (g_vqMutex == NULL || len < OPENFIRE_SCOPE_VIDEO_HEADER || len > OPENFIRE_SCOPE_VIDEO_MAX_PACKET) return false;
  // EN: A slice of another player never enters the queue or the radio, and it is not video for the presence timer:
  //     no DROP, it is not congestion.
  // IT: Una fascia di un altro giocatore non entra mai nella coda ne' nella radio, e non e' video per il timer della
  //     presenza: niente DROP, non e' congestione.
  if (pkt[SCOPE_VIDEO_B_PLAYER] != player) return false;
  g_lastVideoMs = millis();
  // EN: Scope of the pair not active (free, or bound and waiting for its scope): discarded.
  // IT: Mirino della coppia non attivo (libero, o legato e in attesa del suo mirino): scartato.
  if (!g_peerActive) return false;

  const uint16_t frame = videoFrame(pkt);
  xSemaphoreTake(g_vqMutex, portMAX_DELAY);
  if (g_vqCount > VideoTailSlices && videoFrameNewer(frame, g_vqLastFrame)) {
    video_drop = video_drop + g_vqCount;
    g_vqCount = 0;
  }
  if (g_vqCount == OPENFIRE_SCOPE_DONGLE_QUEUE) {   // full: the oldest slice goes out / piena: esce la fascia piu' vecchia
    g_vqHead = (g_vqHead + 1) % OPENFIRE_SCOPE_DONGLE_QUEUE;
    g_vqCount--;
    video_drop = video_drop + 1;
  }
  if (g_sessionFlagPending) {   // first video after START / primo video dopo START
    g_sessionFlagPending = false;
    g_sessionVideoMs = millis();
  }
  ScopeVideoSlot &s = g_vq[(g_vqHead + g_vqCount) % OPENFIRE_SCOPE_DONGLE_QUEUE];
  memcpy(s.data, pkt, len);
  s.len = len;
  s.data[SCOPE_VIDEO_B_SESSION] = video_session;
  s.data[SCOPE_VIDEO_B_FLAGS] = videoFlags(s.data[SCOPE_VIDEO_B_FLAGS]);
  g_vqCount++;
  g_vqLastFrame = frame;
  xSemaphoreGive(g_vqMutex);

  if (g_videoTask != NULL) xTaskNotifyGive(g_videoTask);
  return true;
}

void WirelessScope_::videoStart() {
  if (g_vqMutex == NULL) return;
  xSemaphoreTake(g_vqMutex, portMAX_DELAY);
  video_drop = video_drop + g_vqCount;   // the queue is emptied / la coda si svuota
  g_vqCount = 0;
  video_session = (video_session >= 255) ? 1 : (uint8_t)(video_session + 1);
  g_sessionFlagPending = true;
  xSemaphoreGive(g_vqMutex);
}

void WirelessScope_::videoPause() {
  g_lastPauseMs = millis();
  g_pauseSeen = true;
}

// EN: The slices still waiting are thrown away without counting them as DROP: for the daemon a DROP is congestion
//     of the radio, this is only the start of the video for the scope that came back.
// IT: Le fasce ancora in attesa si buttano senza contarle come DROP: per il demone un DROP e' congestione della
//     radio, questo e' solo l'inizio del video per il mirino rientrato.
static void videoFlush() {
  if (g_vqMutex == NULL) return;
  xSemaphoreTake(g_vqMutex, portMAX_DELAY);
  g_vqCount = 0;
  xSemaphoreGive(g_vqMutex);
}

static bool videoPop(uint8_t *out, uint16_t *len) {
  bool ok = false;
  xSemaphoreTake(g_vqMutex, portMAX_DELAY);
  if (g_vqCount > 0) {
    const ScopeVideoSlot &s = g_vq[g_vqHead];
    memcpy(out, s.data, s.len);
    *len = s.len;
    g_vqHead = (g_vqHead + 1) % OPENFIRE_SCOPE_DONGLE_QUEUE;
    g_vqCount--;
    ok = true;
  }
  xSemaphoreGive(g_vqMutex);
  return ok;
}

static bool videoNewerWaiting(uint16_t frame) {
  xSemaphoreTake(g_vqMutex, portMAX_DELAY);
  const bool newer = (g_vqCount > 0 && videoFrameNewer(g_vqLastFrame, frame));
  xSemaphoreGive(g_vqMutex);
  return newer;
}

// EN: Sending straight from the slice already in memory with sendto() on a BSD socket: WiFiUDP::write() copies every
//     byte, one call each, into its own buffer before the same sendto(). For UDP lwIP does not use MSG_DONTWAIT (it is
//     harmless): the send is handed to the lwIP task and a full Wi-Fi queue comes back as an error, as with WiFiUDP
//     (QFULL, retry at the next send time).
// IT: Invio diretto dalla fascia gia' in memoria con sendto() su un socket BSD: WiFiUDP::write() copia ogni byte, una
//     chiamata ciascuno, nel suo buffer prima della stessa sendto(). Per UDP lwIP non usa MSG_DONTWAIT (e' innocuo):
//     l'invio passa al task di lwIP e una coda Wi-Fi piena torna come errore, come con WiFiUDP (QFULL, nuovo
//     tentativo al prossimo invio).
static int videoSocket() {
  static int sock = -1;
  if (sock >= 0) return sock;
  sock = socket(AF_INET, SOCK_DGRAM, IPPROTO_UDP);
  if (sock < 0) return -1;
  // EN: Same source port as before; without it the packets leave from any port (the scope does not look at it).
  // IT: Stessa porta di partenza di prima; senza, i pacchetti partono da una porta qualsiasi (il mirino non la guarda).
  struct sockaddr_in local = {};
  local.sin_family = AF_INET;
  local.sin_port = htons(OPENFIRE_SCOPE_VIDEO_PORT);
  local.sin_addr.s_addr = htonl(INADDR_ANY);
  bind(sock, (struct sockaddr *)&local, sizeof(local));
  return sock;
}

static bool videoSend(const uint8_t *data, uint16_t len) {
  const int sock = videoSocket();
  if (sock < 0) return false;
  struct sockaddr_in to = {};
  to.sin_family = AF_INET;
  to.sin_port = htons(OPENFIRE_SCOPE_VIDEO_PORT);
  to.sin_addr.s_addr = (uint32_t)WirelessScope.ip_peer;   // network order, as in WiFiUDP / ordine di rete, come in WiFiUDP
  return sendto(sock, data, len, MSG_DONTWAIT, (struct sockaddr *)&to, sizeof(to)) == (int)len;
}

static void videoSendReady(void *arg) {
  xSemaphoreGive(static_cast<SemaphoreHandle_t>(arg));
}

static void videoWaitForSend(int64_t nextSendUs, esp_timer_handle_t timer, SemaphoreHandle_t ready) {
  for (;;) {
    const int64_t remainingUs = nextSendUs - esp_timer_get_time();
    if (remainingUs <= 0) return;
    if (timer != NULL && esp_timer_start_once(timer, (uint64_t)remainingUs) == ESP_OK) {
      xSemaphoreTake(ready, portMAX_DELAY);
    } else {
      vTaskDelay(1);
    }
  }
}

static void scopeVideoTask(void *param) {
  static uint8_t pkt[OPENFIRE_SCOPE_VIDEO_MAX_PACKET];
  // EN: Space the UDP slices even when USB delivers a full frame at once. The Wi-Fi RX pool on the scope is small.
  // IT: Distanzia le fasce UDP anche se la USB consegna tutto il frame insieme. Il pool RX Wi-Fi del mirino e' piccolo.
  static constexpr int64_t SliceGapUs = OPENFIRE_SCOPE_SLICE_GAP_US;   // see/vedi OpenFIRE_Wireless_Scope.h
  static StaticSemaphore_t readyMem;
  const SemaphoreHandle_t ready = xSemaphoreCreateBinaryStatic(&readyMem);
  esp_timer_create_args_t timerArgs = {};
  timerArgs.callback = videoSendReady;
  timerArgs.arg = ready;
  timerArgs.name = "scopeTxGap";
  esp_timer_handle_t timer = NULL;
  if (esp_timer_create(&timerArgs, &timer) != ESP_OK) timer = NULL;
  int64_t nextSendUs = 0;
  uint16_t len = 0;
  uint32_t lastPresenceMs = 0;

  for (;;) {
    ulTaskNotifyTake(pdTRUE, pdMS_TO_TICKS(10));   // a new packet or 10 ms / un pacchetto nuovo oppure 10 ms

    // 1. EN: Video: one packet at a time to the Wi-Fi stack. / IT: video: un pacchetto alla volta allo stack Wi-Fi.
    for (;;) {
      videoWaitForSend(nextSendUs, timer, ready);
      if (!videoPop(pkt, &len)) break;
      if (!g_peerActive) continue;   // the scope left / il mirino se n'e' andato
      const uint16_t frame = videoFrame(pkt);
      g_lastFrameSent = frame;
      bool sent = false;
      for (uint8_t attempt = 0; attempt < OPENFIRE_SCOPE_TX_RETRY; attempt++) {
        if (attempt != 0) videoWaitForSend(nextSendUs, timer, ready);
        if (!g_peerActive || pkt[SCOPE_VIDEO_B_SESSION] != WirelessScope.video_session) break;
        if (attempt != 0 && videoNewerWaiting(frame)) break;
        sent = videoSend(pkt, len);
        nextSendUs = esp_timer_get_time() + SliceGapUs;
        if (sent) break;
        if (attempt == 0) WirelessScope.video_qfull = WirelessScope.video_qfull + 1;
      }
      if (sent) {
        WirelessScope.video_tx_bytes = WirelessScope.video_tx_bytes + len;
      } else {
        xSemaphoreTake(g_vqMutex, portMAX_DELAY);
        if (g_peerActive && pkt[SCOPE_VIDEO_B_SESSION] == WirelessScope.video_session)
          WirelessScope.video_drop = WirelessScope.video_drop + 1;
        xSemaphoreGive(g_vqMutex);
      }
    }

    // 2. EN: Presence: no video from the PC for 200 ms -> header only, slice 0xFF, every 200 ms.
    //        q = 1 (game paused) only with a PAUSE in the last 500 ms, otherwise q = 0 (no source).
    //    IT: Presenza: niente video dal PC per 200 ms -> solo intestazione, fascia 0xFF, ogni 200 ms.
    //        q = 1 (gioco in pausa) solo con una PAUSE negli ultimi 500 ms, altrimenti q = 0 (nessuna sorgente).
    const uint32_t now = millis();
    if (g_peerActive &&
        now - g_lastVideoMs >= OPENFIRE_SCOPE_PRESENCE_IDLE_MS && now - lastPresenceMs >= OPENFIRE_SCOPE_PRESENCE_EVERY_MS) {
      const uint16_t frame = g_lastFrameSent;
      uint8_t presence[OPENFIRE_SCOPE_VIDEO_HEADER];
      presence[SCOPE_VIDEO_B_MARKER]    = OPENFIRE_SCOPE_VIDEO_MARKER;
      presence[SCOPE_VIDEO_B_FLAGS]     = videoFlags(OPENFIRE_SCOPE_VIDEO_VERSION << 4);
      presence[SCOPE_VIDEO_B_FRAME]     = (uint8_t)(frame & 0xFF);
      presence[SCOPE_VIDEO_B_FRAME + 1] = (uint8_t)(frame >> 8);
      presence[SCOPE_VIDEO_B_SLICE]     = OPENFIRE_SCOPE_VIDEO_PRESENCE;
      presence[SCOPE_VIDEO_B_Q]         = (g_pauseSeen && now - g_lastPauseMs < OPENFIRE_SCOPE_PAUSE_VALID_MS) ? 1 : 0;
      presence[SCOPE_VIDEO_B_PLAYER]    = WirelessScope.player;
      presence[SCOPE_VIDEO_B_SESSION]   = WirelessScope.video_session;
      if (videoSend(presence, sizeof(presence))) WirelessScope.video_tx_bytes = WirelessScope.video_tx_bytes + sizeof(presence);
      lastPresenceMs = now;
    }
  }
}

// EN: Mutex in fixed memory (it never fails: no NULL handle). Stack of the task from the heap (on the C5 it can use the
//     LP SRAM); if it cannot be created, pairStep() tries again once per second.
// IT: Mutex in memoria fissa (non fallisce mai: nessun handle NULL). Stack del task dallo heap (sul C5 puo' usare la
//     LP SRAM); se non si puo' creare, pairStep() riprova una volta al secondo.
static StaticSemaphore_t g_vqMutexMem;
static uint32_t          g_videoTaskTryMs = 0;
static void scopeVideoInit() {
  if (g_vqMutex == NULL) g_vqMutex = xSemaphoreCreateMutexStatic(&g_vqMutexMem);
  if (g_videoTask == NULL) {
    g_videoTaskTryMs = millis();
    if (xTaskCreate(scopeVideoTask, "scopeVideo", 4096, NULL, 6, &g_videoTask) != pdPASS) g_videoTask = NULL;   // above the USB task (5) / sopra il task della USB (5)
  }
}

static void scopeVideoEnsure() {
  if (g_videoTask == NULL && (uint32_t)(millis() - g_videoTaskTryMs) >= 1000) scopeVideoInit();
}

#endif // SCOPE_DONGLE

// ===================================================================================
// SCOPE: DONGLE SEARCH AND PAIRING / MIRINO: RICERCA DEL DONGLE E ABBINAMENTO
// ===================================================================================
#ifdef SCOPE

// EN: Directed active search of one network name on one channel, of one BSSID or of any (bssid NULL). The hidden
//     network of a bound dongle answers only a probe with its name: a search with OPENFIRE_SCOPE_SSID finds only the
//     free dongles. Searching the hidden name of a known BSSID, that network heard only in a beacon has no name: it is
//     taken too, it is surely the dongle searched. Without a BSSID a network without name is never taken: it could be
//     any hidden network nearby, and each try would cost a connection attempt. Returns how many BSSIDs went in out
//     (at most max).
// IT: Ricerca attiva mirata di un nome di rete su un canale, di un BSSID o di qualsiasi (bssid NULL). La rete nascosta
//     di un dongle legato risponde solo a una probe con il suo nome: una ricerca con OPENFIRE_SCOPE_SSID trova solo i
//     dongle liberi. Cercando il nome nascosto di un BSSID noto, quella rete sentita solo in un beacon non ha nome: si
//     prende anche lei, e' di sicuro il dongle cercato. Senza BSSID una rete senza nome non si prende mai: potrebbe
//     essere qualsiasi rete nascosta vicina, e ogni prova costerebbe un tentativo di collegamento. Restituisce quanti
//     BSSID sono andati in out (al massimo max).
#define SCOPE_SCAN_MAX              8
#define SCOPE_BOUND_SEARCH_ROUNDS   5   // rounds of the search of a dongle still bound to this scope / giri della ricerca di un dongle ancora legato a questo mirino
static uint8_t scopeScan(const char *ssid, uint8_t ch, const uint8_t *bssid, uint8_t out[][6], uint8_t max) {
  const bool noNameOk = (bssid != NULL && strcmp(ssid, OPENFIRE_SCOPE_SSID) != 0);
  const int16_t n = WiFi.scanNetworks(false, noNameOk, false, OPENFIRE_SCOPE_SCAN_MS_PER_CHANNEL, ch, ssid, bssid);
  uint8_t k = 0;
  for (int16_t j = 0; j < n && k < max; j++) {
    if (WiFi.channel(j) != ch) continue;
    const String name = WiFi.SSID(j);
    if (name != ssid && !(noNameOk && name.length() == 0)) continue;
    const uint8_t *b = WiFi.BSSID(j);
    if (b == NULL || (bssid != NULL && memcmp(b, bssid, 6) != 0)) continue;
    bool dup = false;   // the same dongle from a beacon and from a probe response / lo stesso dongle da un beacon e da una risposta alla probe
    for (uint8_t d = 0; d < k && !dup; d++) dup = (memcmp(out[d], b, 6) == 0);
    if (!dup) memcpy(out[k++], b, 6);
  }
  WiFi.scanDelete();
  return k;
}

// EN: One dongle: connection, Confirm repeated with the same nonce until the OK, then at once the first keepalive
//     (it tells the dongle that the OK was read). False at a refusal (event) or after 3 s without an answer.
// IT: Un dongle: collegamento, Conferma ripetuta con lo stesso numero casuale fino all'OK, poi subito il primo keepalive
//     (dice al dongle che l'OK e' stato letto). False a un rifiuto (evento) o dopo 3 s senza risposta.
bool WirelessScope_::tryDongle(const char *ssid, const uint8_t *bssid, uint8_t ch, const volatile bool &sleepRequested) {
  if (sleepRequested) return false;
  // EN: Bound: never another dongle; with a candidate, only it. / IT: legato: mai un altro dongle; con un candidato, solo lui.
  if (g_bound && memcmp(bssid, g_boundBssid, 6) != 0) return false;
  if (!g_bound && g_cand && memcmp(bssid, g_candBssid, 6) != 0) return false;

  // 1. EN: Connection to that precise dongle (BSSID), fixed address, power save off.
  //    IT: Collegamento proprio a quel dongle (BSSID), indirizzo fisso, risparmio energetico spento.
  WiFi.config(IPAddress(OPENFIRE_SCOPE_IP), IPAddress(OPENFIRE_SCOPE_DONGLE_IP), IPAddress(OPENFIRE_SCOPE_NETMASK));
  WiFi.setSleep(false);
  uint32_t disc0 = g_staDiscCount;
  g_linkUp = false;   // not connected here: only the address of this attempt turns it on / qui non collegato: lo accende solo l'indirizzo di questo tentativo
  WiFi.begin(ssid, NULL, ch, bssid);
  uint32_t t0 = millis();
  while (!sleepRequested && !g_linkUp && g_staDiscCount == disc0 && (millis() - t0 < OPENFIRE_SCOPE_PAIR_TIMEOUT_MS))
    vTaskDelay(pdMS_TO_TICKS(5));
  if (sleepRequested || !g_linkUp) {
    scopeDisconnect();
    return false;
  }
  // EN: Check that power save is really off once connected. / IT: verifica che il risparmio energetico sia davvero spento a collegamento avvenuto.
  wifi_ps_type_t ps;
  if (esp_wifi_get_ps(&ps) == ESP_OK && ps != WIFI_PS_NONE) esp_wifi_set_ps(WIFI_PS_NONE);

  // 2. EN: Confirm with the player, again every second with the same nonce: the dongle answers OK again.
  //        Paired at the first OK with the same random number; the copies are ignored. It also stops at once if the
  //        dongle removes the scope (other player, or other scope already bound to it).
  //    IT: Conferma con il giocatore, di nuovo ogni secondo con lo stesso numero casuale: il dongle risponde di nuovo OK.
  //        Abbinato al primo OK con lo stesso numero casuale; le copie si ignorano. Si ferma subito anche se il
  //        dongle toglie il mirino (altro giocatore, o altro mirino gia' legato a lui).
  Scope_Pair_Msg msg = { OPENFIRE_SCOPE_PAIR_MARKER, OPENFIRE_SCOPE_PAIR_VERSION, SCOPE_PAIR_MSG::SCOPE_PAIR_CONFIRM, player, esp_random() };
  udp_pair.begin(OPENFIRE_SCOPE_PAIR_PORT);
  bool paired = false;
  bool okBound = false;   // the dongle said it is already bound to this scope / il dongle ha detto di essere gia' legato a questo mirino
  bool sent = false;
  uint32_t lastTx = 0;
  disc0 = g_staDiscCount;
  t0 = millis();
  while (!sleepRequested && !paired && g_linkUp && g_staDiscCount == disc0 && (millis() - t0 < OPENFIRE_SCOPE_PAIR_TIMEOUT_MS)) {
    if (!sent || millis() - lastTx >= OPENFIRE_SCOPE_CONFIRM_REPEAT_MS) {
      udp_pair.beginPacket(IPAddress(OPENFIRE_SCOPE_DONGLE_IP), OPENFIRE_SCOPE_PAIR_PORT);
      udp_pair.write((const uint8_t *)&msg, sizeof(msg));
      udp_pair.endPacket();
      lastTx = millis();
      sent = true;
    }
    // EN: A packet of another length is thrown away: left unread it would stop every next parsePacket().
    // IT: Un pacchetto di altra lunghezza si butta: lasciato non letto fermerebbe ogni parsePacket() successivo.
    const int pairLen = udp_pair.parsePacket();
    if (pairLen > 0 && pairLen != (int)sizeof(Scope_Pair_Msg)) udp_pair.clear();
    if (pairLen == (int)sizeof(Scope_Pair_Msg)) {
      Scope_Pair_Msg rx;
      udp_pair.read((uint8_t *)&rx, sizeof(rx));
      paired = (rx.marker == OPENFIRE_SCOPE_PAIR_MARKER && rx.version == OPENFIRE_SCOPE_PAIR_VERSION &&
                (rx.type == SCOPE_PAIR_MSG::SCOPE_PAIR_OK || rx.type == SCOPE_PAIR_MSG::SCOPE_PAIR_OK_BOUND) &&
                rx.nonce == msg.nonce);
      if (paired) okBound = (rx.type == SCOPE_PAIR_MSG::SCOPE_PAIR_OK_BOUND);
    }
    if (!paired) vTaskDelay(pdMS_TO_TICKS(1));
  }

  // 3. EN: First keepalive at once: the OK was read. A new pairing makes the dongle hide its network and disconnect
  //        the scope once: the main comes back here and the scope goes straight back to its dongle.
  //    IT: Primo keepalive subito: l'OK e' stato letto. Un abbinamento nuovo fa nascondere la rete al dongle e scollegare
  //        il mirino una volta: il main torna qui e il mirino torna subito al suo dongle.
  if (paired) {
    msg.type = SCOPE_PAIR_MSG::SCOPE_PAIR_KEEPALIVE;
    g_pairNonce = msg.nonce;
    udp_pair.beginPacket(IPAddress(OPENFIRE_SCOPE_DONGLE_IP), OPENFIRE_SCOPE_PAIR_PORT);
    udp_pair.write((const uint8_t *)&msg, sizeof(msg));
    udp_pair.endPacket();
  }
  udp_pair.stop();

  if (paired) {
    // EN: OK_BOUND, or any OK on the hidden name of this scope: the dongle is bound to it, the pair is fixed until the
    //     restart of the scope. Plain OK on the visible network: candidate (bound already: the same dongle, restarted,
    //     binds again).
    // IT: OK_BOUND, o qualsiasi OK sul nome nascosto di questo mirino: il dongle e' legato a lui, la coppia si fissa
    //     fino al riavvio del mirino. OK semplice sulla rete visibile: candidato (gia' legato: lo stesso dongle,
    //     riavviato, si lega di nuovo).
    if (okBound || strcmp(ssid, OPENFIRE_SCOPE_SSID) != 0) {
      if (!g_bound) memcpy(g_boundBssid, bssid, 6);
      g_bound = true;
      g_cand = false;
    } else if (!g_bound) {
      memcpy(g_candBssid, bssid, 6);
      g_cand = true;
    }
    g_candCh = ch;
    g_candOkMs = millis();
    g_candRefused = 0;
    g_boundCh = ch;
    channel = ch;
    memcpy(mac_peer, bssid, 6);
    ip_peer = IPAddress(OPENFIRE_SCOPE_DONGLE_IP);
    link_state = SCOPE_LINK_STATE::SCOPE_LINK_PAIRED;
    // EN: The link may have dropped while the OK was arriving: the event found the scope still searching.
    //     PAIRED is written before reading the link, the event clears the link before reading the state: in every
    //     order a lost link ends in SEARCH.
    // IT: Il collegamento puo' essere caduto mentre arrivava l'OK: l'evento ha trovato il mirino ancora in ricerca.
    //     PAIRED si scrive prima di leggere il collegamento, l'evento spegne il collegamento prima di leggere lo
    //     stato: in qualsiasi ordine un collegamento perso finisce in SEARCH.
    if (g_linkUp) return true;
    link_state = SCOPE_LINK_STATE::SCOPE_LINK_SEARCH;
  }
  scopeDisconnect();   // disconnecting also frees the dongle / scollegandosi libera anche il dongle
  return false;
}

bool WirelessScope_::connection_scope(uint8_t player_number, const volatile bool &sleepRequested) {
  player = player_number;
  scopeDisconnect();   // from a lost link: no connection still in progress / da un collegamento perso: nessun collegamento ancora in corso

  // EN: Every new pairing starts from zero: no slice and no pause seen. / IT: ogni nuovo abbinamento riparte da zero: nessuna fascia e nessuna pausa vista.
  video_slice_seen = false;
  video_pause_seen = false;

  // EN: Name of the hidden network of a dongle bound to this scope: from its own MAC. / IT: nome della rete nascosta di un dongle legato a questo mirino: dal proprio MAC.
  char boundSsid[OPENFIRE_SCOPE_SSID_SIZE];
  scopeBoundSsid(boundSsid, mac_local);
  uint8_t found[SCOPE_SCAN_MAX][6];

  auto tryAvailable = [&](const char *ssid, const uint8_t *bssid, uint8_t ch) {
    return tryDongle(ssid, bssid, ch, sleepRequested);
  };
  while (!sleepRequested) {
    link_state = SCOPE_LINK_STATE::SCOPE_LINK_SEARCH;

    if (g_bound) {
      // 1. EN: Bound: only its dongle, until the restart of the scope. First straight to name, BSSID and channel known.
      //    IT: Legato: solo il suo dongle, fino al riavvio del mirino. Prima dritto a nome, BSSID e canale noti.
      if (tryAvailable(boundSsid, g_boundBssid, g_boundCh)) return true;
      // 2. EN: Then the same BSSID on the 4 channels, with its hidden name or with the name of a free dongle
      //        (the dongle restarted: free and visible, maybe on another channel).
      //    IT: Poi lo stesso BSSID sui 4 canali, con il suo nome nascosto o con il nome di un dongle libero
      //        (il dongle si e' riavviato: libero e visibile, magari su un altro canale).
      for (uint8_t i = 0; i < OPENFIRE_SCOPE_N_CHANNELS && !sleepRequested; i++) {
        const uint8_t ch = g_scopeChannels[i];
        if (scopeScan(boundSsid, ch, g_boundBssid, found, 1) && tryAvailable(boundSsid, g_boundBssid, ch)) return true;
        if (!sleepRequested && scopeScan(OPENFIRE_SCOPE_SSID, ch, g_boundBssid, found, 1) && tryAvailable(OPENFIRE_SCOPE_SSID, g_boundBssid, ch)) return true;
      }
      continue;   // never another dongle / mai un altro dongle
    }

    if (g_cand) {
      // 2b. EN: Candidate: first its hidden name (it has bound itself meanwhile), then the visible network (its first
      //         keepalive was lost and it is free again).
      //     IT: Candidato: prima il suo nome nascosto (nel frattempo si e' legato), poi la rete visibile (il suo primo
      //         keepalive si e' perso ed e' di nuovo libero).
      if (tryAvailable(boundSsid, g_candBssid, g_candCh)) return true;
      bool refused = false;
      for (uint8_t i = 0; i < OPENFIRE_SCOPE_N_CHANNELS && g_cand && !g_bound && !sleepRequested; i++) {
        const uint8_t ch = g_scopeChannels[i];
        if (scopeScan(boundSsid, ch, g_candBssid, found, 1) && tryAvailable(boundSsid, g_candBssid, ch)) return true;
        if (!sleepRequested && scopeScan(OPENFIRE_SCOPE_SSID, ch, g_candBssid, found, 1)) {
          if (tryAvailable(OPENFIRE_SCOPE_SSID, g_candBssid, ch)) return true;
          refused = true;   // visible, so not bound to this scope, and it did not take it / visibile, quindi non legato a questo mirino, e non lo ha preso
        }
      }
      if (sleepRequested) return false;
      if (refused) g_candRefused++;
      if (!g_bound && (g_candRefused >= SCOPE_CAND_REFUSALS || (int32_t)(millis() - g_candOkMs) > SCOPE_CAND_KEEP_MS)) {
        g_cand = false;   // back to the general search / di nuovo la ricerca generale
        g_candRefused = 0;
      }
      continue;
    }

    // 3. EN: Not bound (just powered on): first a dongle still bound to this scope, by the name made from its MAC.
    //        A dongle bound to another scope or to another player refuses it at once.
    //    IT: Non legato (appena acceso): prima un dongle ancora legato a questo mirino, con il nome ricavato dal suo MAC.
    //        Un dongle legato a un altro mirino o a un altro giocatore lo rifiuta subito.
    //    EN: Bound during a try (the OK arrived, then the link dropped at once): the generic search stops here and
    //        the next round goes to the bound branch, only to that BSSID.
    //    IT: Legato durante un tentativo (l'OK e' arrivato, poi il collegamento e' caduto subito): la ricerca generica
    //        si ferma qui e il giro successivo va nel ramo del legame, solo verso quel BSSID.
    //    EN: More rounds: one directed probe per channel can be lost, and then the scope would take a free dongle
    //        while its own one stays reserved to it.
    //    IT: Piu' giri: una sola probe mirata per canale si puo' perdere, e allora il mirino prenderebbe un dongle
    //        libero mentre il suo resta riservato a lui.
    for (uint8_t r = 0; r < SCOPE_BOUND_SEARCH_ROUNDS && !g_bound && !g_cand && !sleepRequested; r++) {
      for (uint8_t i = 0; i < OPENFIRE_SCOPE_N_CHANNELS && !g_bound && !g_cand && !sleepRequested; i++) {
        const uint8_t ch = g_scopeChannels[i];
        const uint8_t n = scopeScan(boundSsid, ch, NULL, found, SCOPE_SCAN_MAX);
        for (uint8_t j = 0; j < n && !g_bound && !g_cand && !sleepRequested; j++) if (tryAvailable(boundSsid, found[j], ch)) return true;
      }
    }

    // 4. EN: Then every free dongle in turn, also more than one on the same channel: a refused or silent one is
    //        skipped and the next one is tried. A bound dongle is hidden and does not answer this search.
    //    IT: Poi ogni dongle libero a turno, anche piu' di uno sullo stesso canale: uno che rifiuta o non risponde si
    //        salta e si prova il successivo. Un dongle legato e' nascosto e non risponde a questa ricerca.
    //    EN: An OK during a try (candidate) stops it too: never two dongles for one scope.
    //    IT: Anche un OK durante un tentativo (candidato) la ferma: mai due dongle per un mirino.
    for (uint8_t i = 0; i < OPENFIRE_SCOPE_N_CHANNELS && !g_bound && !g_cand && !sleepRequested; i++) {
      const uint8_t ch = g_scopeChannels[i];
      const uint8_t n = scopeScan(OPENFIRE_SCOPE_SSID, ch, NULL, found, SCOPE_SCAN_MAX);
      for (uint8_t j = 0; j < n && !g_bound && !g_cand && !sleepRequested; j++) if (tryAvailable(OPENFIRE_SCOPE_SSID, found[j], ch)) return true;
    }
  }
  return false;
}

bool WirelessScope_::pairedBound() {
  return g_bound && link_state >= SCOPE_LINK_STATE::SCOPE_LINK_PAIRED;
}

uint8_t WirelessScope_::linkLostReason() {
  return g_linkLostReason;
}

// ===================================================================================
// SCOPE: POWER SAVING / MIRINO: RISPARMIO ENERGETICO
// ===================================================================================
// EN: Power saving of the scope: the dongle is left at once (it keeps the pair in RAM and waits), the Wi-Fi is
//     stopped. radioWake() starts it again with the same radio settings, and the search goes straight back to the
//     dongle of the pair. The pair of the scope stays: the light sleep keeps the RAM.
// IT: Risparmio energetico del mirino: si lascia subito il dongle (tiene la coppia in RAM e aspetta), il Wi-Fi si
//     ferma. radioWake() lo riavvia con le stesse impostazioni radio, e la ricerca torna subito al dongle della
//     coppia. La coppia del mirino resta: il light sleep conserva la RAM.
bool WirelessScope_::radioSleep() {
  WiFi.disconnect();   // the dongle sees the scope leave at once / il dongle vede subito uscire il mirino
  const bool stopped = esp_wifi_stop() == ESP_OK;
  if (stopped) {
    g_staAssoc = false;
    g_linkUp = false;
  }
  if (player != 0) link_state = SCOPE_LINK_STATE::SCOPE_LINK_SEARCH;
  return stopped;
}

void WirelessScope_::radioWake() {
  if (esp_wifi_start() != ESP_OK) {
    WiFi.mode(WIFI_OFF);
    WiFi.mode(WIFI_STA);
  }
  applyRadioSettings(WIFI_IF_STA);
}

// ===================================================================================
// SCOPE: KEEPALIVE / MIRINO: KEEPALIVE
// ===================================================================================
// EN: One keepalive per second to the dongle while paired, also without video and with the display off: it keeps the
//     station alive for the driver of the access point (10 s of silence and the dongle frees the place). Same nonce
//     and player of the pairing: the dongle ignores the keepalives of an old pair.
//     Called by the loop of the main, which is free while paired: no task of its own (its stack, about 3 KB of
//     internal memory, was missing to the output bands of the video).
// IT: Un keepalive al secondo al dongle mentre e' abbinato, anche senza video e con il display spento: tiene viva la
//     stazione per il driver dell'access point (10 s di silenzio e il dongle libera il posto). Stesso numero casuale
//     e giocatore dell'abbinamento: il dongle ignora i keepalive di una coppia vecchia.
//     Chiamata dal loop del main, che e' libero mentre e' abbinato: nessun task suo (il suo stack, circa 3 KB di
//     memoria interna, mancava alle fasce di uscita del video).
void WirelessScope_::keepaliveService() {
  static int sock = -1;
  static uint32_t lastMs = 0;
  if (link_state < SCOPE_LINK_STATE::SCOPE_LINK_PAIRED) return;
  // EN: Start the RX task only once definitively bound, keeping full heap for the hidden-SSID reconnect.
  // IT: Avvia il task RX solo da legati definitivamente, lasciando tutto lo heap per la riconnessione alla rete nascosta.
  if (g_bound) scopeRxInit();
  if ((uint32_t)(millis() - lastMs) < OPENFIRE_SCOPE_KEEPALIVE_MS) return;
  lastMs = millis();
  if (sock < 0) {
    sock = socket(AF_INET, SOCK_DGRAM, IPPROTO_UDP);
    if (sock < 0) return;
  }
  struct sockaddr_in to = {};
  to.sin_family = AF_INET;
  to.sin_port = htons(OPENFIRE_SCOPE_PAIR_PORT);
  const uint8_t ip[4] = { OPENFIRE_SCOPE_DONGLE_IP };
  memcpy(&to.sin_addr.s_addr, ip, 4);   // network order / ordine di rete
  const Scope_Pair_Msg msg = { OPENFIRE_SCOPE_PAIR_MARKER, OPENFIRE_SCOPE_PAIR_VERSION, SCOPE_PAIR_MSG::SCOPE_PAIR_KEEPALIVE,
                               player, g_pairNonce };
  // EN: A failed send (link just lost) is not repeated: the next one is in a second. / IT: un invio fallito (collegamento appena perso) non si ripete: il prossimo e' fra un secondo.
  sendto(sock, &msg, sizeof(msg), 0, (struct sockaddr *)&to, sizeof(to));
}

// ===================================================================================
// SCOPE: VIDEO RECEPTION / MIRINO: RICEZIONE DEL VIDEO
// ===================================================================================
// EN: A task above lwIP receives every UDP packet as soon as it arrives, straight into the ring (BSD socket: no copy
//     through WiFiUDP). The ring is in bytes: every slice takes only its length plus the 4 bytes 0xFF, rounded to 4
//     (a usual slice of ~300 bytes does not hold a whole place of 1412 bytes any more). With the ring full the packet
//     is read anyway and lost (video_rx_full), so that lwIP never holds old packets. The decoder takes the slices from
//     g_rxFull in order of arrival and gives them back with videoRelease(): the space goes back in the same order.
// IT: Un task sopra lwIP riceve ogni pacchetto UDP appena arriva, direttamente nell'anello (socket BSD: nessuna copia
//     attraverso WiFiUDP). L'anello e' in byte: ogni fascia occupa solo la sua lunghezza piu' i 4 byte 0xFF, arrotondata
//     a 4 (una fascia normale da ~300 byte non tiene piu' un posto intero da 1412 byte). Con l'anello pieno il pacchetto
//     si legge comunque e si perde (video_rx_full), cosi' lwIP non trattiene mai pacchetti vecchi. Il decoder prende le
//     fasce da g_rxFull in ordine di arrivo e le rende con videoRelease(): lo spazio torna libero nello stesso ordine.
// EN: Ring and queue in fixed memory, reserved at the build: they cannot be missing at runtime (the ring is larger
//     than the LP SRAM, so it would take main SRAM anyway). The stack of the task instead from the heap: on the C5 the
//     heap includes also the LP SRAM (16 KB), that the allocator can use for stacks, while a fixed array always takes
//     main SRAM, the one the Wi-Fi needs. Its creation is checked and tried again until it succeeds.
// IT: Anello e coda in memoria fissa, riservata alla compilazione: non possono mancare durante il funzionamento
//     (l'anello e' piu' grande della LP SRAM, quindi prenderebbe comunque SRAM principale). Lo stack del task invece
//     dallo heap: sul C5 lo heap comprende anche la LP SRAM (16 KB), che l'allocatore puo' usare per gli stack, mentre
//     un array fisso prende sempre SRAM principale, quella che serve al Wi-Fi. La sua creazione si controlla e si
//     riprova finche' riesce.
alignas(4) static uint8_t g_rxRing[OPENFIRE_SCOPE_RX_BYTES];
static StaticQueue_t g_rxFullQueue;
static uint8_t       g_rxFullStorage[OPENFIRE_SCOPE_RX_PACKETS];
static bool          g_rxTaskOn = false;
static uint16_t      g_rxOff[OPENFIRE_SCOPE_RX_PACKETS];    // start of the slice / inizio della fascia
static uint16_t      g_rxLen[OPENFIRE_SCOPE_RX_PACKETS];    // length of the slice / lunghezza della fascia
static uint16_t      g_rxEnd[OPENFIRE_SCOPE_RX_PACKETS];    // end of its space / fine del suo spazio
static uint16_t      g_rxSize[OPENFIRE_SCOPE_RX_PACKETS];   // bytes taken, with the end of the ring skipped before it / byte presi, con la fine dell'anello saltata prima
static bool          g_rxDone[OPENFIRE_SCOPE_RX_PACKETS];   // given back, waiting for the older ones / restituita, aspetta quelle piu' vecchie
static uint8_t       g_rxHead = 0, g_rxTail = 0, g_rxCount = 0;   // slices: next, oldest, in the ring / fasce: prossima, piu' vecchia, nell'anello
static uint16_t      g_rxWr = 0, g_rxRd = 0;                // bytes: next free, oldest taken / byte: prossimo libero, piu' vecchio preso
static uint16_t      g_rxUsed = 0;                          // bytes taken / byte presi
static portMUX_TYPE  g_rxMux = portMUX_INITIALIZER_UNLOCKED;
static QueueHandle_t g_rxFull = NULL;
static portMUX_TYPE  g_stateMux = portMUX_INITIALIZER_UNLOCKED;

// EN: Bytes taken in the ring by a slice of n bytes: margin included, in 4-byte steps.
// IT: Byte presi nell'anello da una fascia di n byte: margine compreso, a passi di 4 byte.
static inline uint16_t rxSpace(uint16_t n) { return (uint16_t)((n + OPENFIRE_SCOPE_RX_MARGIN + 3) & ~3); }

// EN: Room for need bytes in one piece (before the reception OPENFIRE_SCOPE_RX_SLOT, the maximum size): its offset, or
//     -1 with the ring full. If the end of the ring is too short it starts again from 0 and *skip is the end left empty.
//     Only the reception task takes room, so nothing changes it before rxCommit() (the decoder only gives back).
// IT: Spazio per need byte in un pezzo solo (prima della ricezione OPENFIRE_SCOPE_RX_SLOT, la misura massima): il suo
//     offset, o -1 con l'anello pieno. Se la fine dell'anello e' troppo corta riparte da 0 e *skip e' la fine lasciata vuota.
//     Solo il task di ricezione prende spazio, quindi niente lo cambia prima di rxCommit() (il decoder lo rende soltanto).
static int rxReserve(uint16_t *skip, uint16_t need) {
  int off = -1;
  *skip = 0;
  portENTER_CRITICAL(&g_rxMux);
  if (g_rxCount < OPENFIRE_SCOPE_RX_PACKETS) {
    if (g_rxUsed == 0) g_rxWr = g_rxRd = 0;   // empty: from the start, the most room in one piece / vuoto: dall'inizio, il piu' spazio in un pezzo
    if (g_rxUsed == 0 || g_rxWr > g_rxRd) {
      if (OPENFIRE_SCOPE_RX_BYTES - g_rxWr >= need) off = g_rxWr;
      else if (g_rxRd >= need) { off = 0; *skip = (uint16_t)(OPENFIRE_SCOPE_RX_BYTES - g_rxWr); }
    } else if (g_rxWr < g_rxRd) {
      if (g_rxRd - g_rxWr >= need) off = g_rxWr;
    }   // EN: write == read with bytes taken: full / IT: scrittura == lettura con byte presi: pieno
  }
  portEXIT_CRITICAL(&g_rxMux);
  return off;
}

// EN: The slice of n bytes received at off (margin already written) enters the ring: its number for g_rxFull.
// IT: La fascia di n byte ricevuta a off (margine gia' scritto) entra nell'anello: il suo numero per g_rxFull.
static uint8_t rxCommit(int off, uint16_t skip, uint16_t n) {
  const uint16_t size = rxSpace(n);
  portENTER_CRITICAL(&g_rxMux);
  const uint8_t d = g_rxHead;
  g_rxOff[d] = (uint16_t)off;
  g_rxLen[d] = n;
  g_rxEnd[d] = (uint16_t)(off + size);
  g_rxSize[d] = (uint16_t)(skip + size);
  g_rxDone[d] = false;
  g_rxHead = (uint8_t)((d + 1) % OPENFIRE_SCOPE_RX_PACKETS);
  g_rxCount++;
  g_rxWr = (uint16_t)(off + size);
  g_rxUsed = (uint16_t)(g_rxUsed + skip + size);
  portEXIT_CRITICAL(&g_rxMux);
  return d;
}

static void scopeRxTask(void *param) {
  static uint8_t scratch[OPENFIRE_SCOPE_RX_SLOT];   // packet received with the ring full / pacchetto ricevuto con l'anello pieno
  int sock = -1;

  for (;;) {
    if (sock < 0) {
      sock = socket(AF_INET, SOCK_DGRAM, IPPROTO_UDP);
      if (sock >= 0) {
        struct sockaddr_in addr = {};
        addr.sin_family = AF_INET;
        addr.sin_port = htons(OPENFIRE_SCOPE_VIDEO_PORT);
        addr.sin_addr.s_addr = htonl(INADDR_ANY);
        if (bind(sock, (struct sockaddr *)&addr, sizeof(addr)) != 0) { close(sock); sock = -1; }
      }
      if (sock < 0) { vTaskDelay(pdMS_TO_TICKS(100)); continue; }
    }

    uint16_t skip;
    int off = rxReserve(&skip, OPENFIRE_SCOPE_RX_SLOT);
    uint8_t *buf = (off >= 0) ? &g_rxRing[off] : scratch;

    // EN: One byte more than the maximum: a longer packet is recognised and discarded. / IT: un byte oltre il massimo: un pacchetto piu' lungo si riconosce e si scarta.
    const int n = recv(sock, buf, OPENFIRE_SCOPE_VIDEO_MAX_PACKET + 1, 0);
    if (n < 0) { close(sock); sock = -1; vTaskDelay(pdMS_TO_TICKS(10)); continue; }

    // EN: Checks common to slices and presence: marker, version, flags 0-2 at 0, player of this pair.
    // IT: Controlli comuni a fasce e presenza: marcatore, versione, flag 0-2 a 0, giocatore di questa coppia.
    if (n < OPENFIRE_SCOPE_VIDEO_HEADER || n > OPENFIRE_SCOPE_VIDEO_MAX_PACKET ||
        WirelessScope.link_state < SCOPE_LINK_STATE::SCOPE_LINK_PAIRED ||
        buf[SCOPE_VIDEO_B_MARKER] != OPENFIRE_SCOPE_VIDEO_MARKER ||
        (buf[SCOPE_VIDEO_B_FLAGS] >> 4) != OPENFIRE_SCOPE_VIDEO_VERSION ||
        (buf[SCOPE_VIDEO_B_FLAGS] & 0x07) != 0 ||
        buf[SCOPE_VIDEO_B_PLAYER] != WirelessScope.player) {
      WirelessScope.video_rx_bad = WirelessScope.video_rx_bad + 1;
      continue;
    }

    // EN: Presence: session, frame number and the 1-100 range of q are ignored; only q = 1 (pause) counts.
    // IT: Presenza: sessione, numero di frame e intervallo 1-100 di q si ignorano; conta solo q = 1 (pausa).
    if (buf[SCOPE_VIDEO_B_SLICE] == OPENFIRE_SCOPE_VIDEO_PRESENCE) {
      if (buf[SCOPE_VIDEO_B_Q] == 1) {
        WirelessScope.video_pause_ms = millis();
        WirelessScope.video_pause_seen = true;
      }
      continue;
    }

    if (n == OPENFIRE_SCOPE_VIDEO_HEADER || buf[SCOPE_VIDEO_B_SLICE] >= OPENFIRE_SCOPE_VIDEO_SLICES ||
        buf[SCOPE_VIDEO_B_Q] < 1 || buf[SCOPE_VIDEO_B_Q] > 100 || buf[SCOPE_VIDEO_B_SESSION] == 0) {
      WirelessScope.video_rx_bad = WirelessScope.video_rx_bad + 1;
      continue;
    }

    WirelessScope.video_slice_ms = millis();
    WirelessScope.video_slice_seen = true;
    if (off < 0) {
      // EN: The ring was full before the wait: room may have come back meanwhile. Now the length is known: only its
      //     room is needed, not the maximum size.
      // IT: L'anello era pieno prima dell'attesa: nel frattempo lo spazio puo' essere tornato. Ora la lunghezza e' nota:
      //     serve solo il suo spazio, non la misura massima.
      off = rxReserve(&skip, rxSpace((uint16_t)n));
      if (off < 0) {   // ring full / anello pieno
        WirelessScope.video_rx_full = WirelessScope.video_rx_full + 1;
        continue;
      }
      memcpy(&g_rxRing[off], scratch, n);
      buf = &g_rxRing[off];
    }
    memset(&buf[n], 0xFF, OPENFIRE_SCOPE_RX_MARGIN);
    const uint8_t d = rxCommit(off, skip, (uint16_t)n);
    xQueueSend(g_rxFull, &d, 0);   // never full: at most OPENFIRE_SCOPE_RX_PACKETS slices exist / mai piena: esistono al massimo OPENFIRE_SCOPE_RX_PACKETS fasce
    WirelessScope.video_rx_slices = WirelessScope.video_rx_slices + 1;
  }
}

static uint32_t g_rxTaskTryMs = 0;
static void scopeRxQueueInit() {
  if (g_rxFull == NULL) g_rxFull = xQueueCreateStatic(OPENFIRE_SCOPE_RX_PACKETS, sizeof(uint8_t), g_rxFullStorage, &g_rxFullQueue);
}
static void scopeRxInit() {
  scopeRxQueueInit();
  if (g_rxTaskOn) return;
  if (g_rxTaskTryMs != 0 && (uint32_t)(millis() - g_rxTaskTryMs) < 1000) return;
  g_rxTaskTryMs = millis();
  g_rxTaskOn = (xTaskCreate(scopeRxTask, "scopeRx", 3072, NULL, OPENFIRE_SCOPE_RX_TASK_PRIO, NULL) == pdPASS);
}

int WirelessScope_::videoReceive(uint32_t wait_ms) {
  uint8_t s;
  if (g_rxFull == NULL) { vTaskDelay(pdMS_TO_TICKS(wait_ms ? wait_ms : 1)); return -1; }
  return (xQueueReceive(g_rxFull, &s, pdMS_TO_TICKS(wait_ms)) == pdTRUE) ? (int)s : -1;
}

const uint8_t *WirelessScope_::videoSlot(int slot, uint16_t *len) {
  *len = g_rxLen[slot];
  return &g_rxRing[g_rxOff[slot]];
}

// EN: The space goes back from the oldest slice: one given back out of order waits for the older ones.
// IT: Lo spazio torna libero dalla fascia piu' vecchia: una restituita fuori ordine aspetta quelle piu' vecchie.
void WirelessScope_::videoRelease(int slot) {
  portENTER_CRITICAL(&g_rxMux);
  g_rxDone[slot] = true;
  while (g_rxCount > 0 && g_rxDone[g_rxTail]) {
    g_rxDone[g_rxTail] = false;
    g_rxRd = g_rxEnd[g_rxTail];
    g_rxUsed = (uint16_t)(g_rxUsed - g_rxSize[g_rxTail]);
    g_rxTail = (uint8_t)((g_rxTail + 1) % OPENFIRE_SCOPE_RX_PACKETS);
    g_rxCount--;
  }
  portEXIT_CRITICAL(&g_rxMux);
}

void WirelessScope_::videoActive(bool on) {
  // EN: Read and write together: the Wi-Fi event of a lost link cannot fall in between (single core).
  // IT: Lettura e scrittura insieme: l'evento Wi-Fi di un collegamento perso non puo' cadere in mezzo (un solo core).
  portENTER_CRITICAL(&g_stateMux);
  if (on && link_state == SCOPE_LINK_STATE::SCOPE_LINK_PAIRED) link_state = SCOPE_LINK_STATE::SCOPE_LINK_VIDEO;
  else if (!on && link_state == SCOPE_LINK_STATE::SCOPE_LINK_VIDEO) link_state = SCOPE_LINK_STATE::SCOPE_LINK_PAIRED;
  portEXIT_CRITICAL(&g_stateMux);
}

#endif // SCOPE

#endif // OPENFIRE_WIRELESS_ENABLE
