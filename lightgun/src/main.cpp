/*!
 * @file main.cpp
 * @brief OpenFIRE Esp32 - 4IR LED Lightgun wireless sketch w/ support for force feedback and other features.
 * Forked from OpenFIRE firmware v6.2 from https://github.com/TeamOpenFIRE/OpenFIRE-Firmware
 * which in itself is forked from IR-GUN4ALL v4.2, which is based on Prow's Enhanced Fork from https://github.com/Prow7/ir-light-gun,
 * which in itself is based on the 4IR Beta "Big Code Update" SAMCO project from https://github.com/samuelballantyne/IR-Light-Gun
 * @n CPP file for Samco Light Gun 4 LED setup
 *
 * @copyright alessandro-satanassi, https://github.com/alessandro-satanassi, 2026
 * @copyright GNU Lesser General Public License
 *
 * @author [Alessandro Satanassi](alessandro@cittini.it)
 * @version V6.2.0 stable
 * @date 2026
 * 
 * I thank you for producing the first original code:
 * 
 * @copyright Samco, https://github.com/samuelballantyne, June 2020
 * @copyright Mike Lynch, July 2021
 * @copyright That One Seong, https://github.com/SeongGino, 2024
 * @copyright GNU Lesser General Public License
 *
 * @author [Sam Ballantyne](samuelballantyne@hotmail.com)
 * @author Mike Lynch
 * @author [That One Seong](SeongsSeongs@gmail.com)
 * @date 2025
 */

#include "OpenFIREmain.h"
#include "boards/OpenFIREshared.h"
#include "OpenFIREcolors.h"
#include "OpenFIRElights.h"
#include "OpenFIREserial.h"
#include "OpenFIREFeedback.h"
#include "OpenFIREprefs.h"
#include "OpenFIREconstant.h"
#include "OpenFIREstandby.h"
#include "OpenFIREscope.h"

// #include "web_assets.h"
#include "OpenFIREweb.h"
#include "OpenFIREusbnet.h"

//#include "class/net/net_device.h"
//extern "C" volatile bool OF_NcmDataInterfaceReady;

#if defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_USB_NCM)
    #include "class/net/net_device.h"
    extern "C" volatile bool OF_NcmDataInterfaceReady;

    // CDC is created after the boot choice, not by the Arduino core. Route
    // early diagnostics through the same safe stream used by the firmware.
    #undef Serial
    #define Serial (*Serial_OpenFIRE_Stream)
#endif

// ===================================================================================
// OS ABSTRACTION: DELAY REDEFINITION / RIDEFINIZIONE DEL DELAY (FREERTOS)
// ===================================================================================
// By replacing the native blocking function with vTaskDelay, we ensure that
// the FreeRTOS scheduler can yield control to other tasks (e.g., radio or display)
// during wait periods, preventing the entire operating system from stalling.
// /
// Sostituendo la funzione nativa bloccante con vTaskDelay, garantiamo che 
// lo scheduler di FreeRTOS possa cedere il controllo ad altri task (es. radio o display) 
// durante le attese, prevenendo lo stallo dell'intero sistema operativo.
#ifdef ARDUINO_ARCH_ESP32  // [ESP32_PORT]
    #define delay(ms) vTaskDelay(pdMS_TO_TICKS(ms))                    
#endif //ARDUINO_ARCH_ESP32

// ===================================================================================
// DISPLAY RESOURCE SHARING / CONDIVISIONE RISORSE DISPLAY
// ===================================================================================
// By exposing a reference pointer (*&), we allow the Wireless module—isolated
// in other threads—to inject status animations (e.g., "Searching...")
// directly onto the display, bypassing standard firmware encapsulation.
// /
// Esponendo un puntatore reference (*&), permettiamo al modulo Wireless, isolato 
// in altri thread, di iniettare animazioni di stato (es. "Searching...") 
// direttamente sul display, aggirando l'incapsulamento standard del firmware.
// ========== enables wireless module to use the display / serve per usare display da parte wireless =============
#ifdef USES_DISPLAY
    #ifdef USE_LOVYAN_GFX
        LGFX_SSD1306 *&display_OLED  = FW_Common::OLED.display;   //aggiunto inline per condividerla
    #else
        Adafruit_SSD1306 *&display_OLED  = FW_Common::OLED.display; //aggiunto inline per condividerla
    #endif
#endif // USES_DISPLAY
// ========== END enables wireless module to use the display / fine serve per usare display da parte wireless =============


// ===================================================================================
// MULTITHREADING (CORE 1) AND WATCHDOG / MULTITHREADING (CORE 1) E WATCHDOG
// ===================================================================================
// The dual-core setup frees up valuable cycles. However, vTaskDelay(1)
// is architecturally essential: it forces the task to sleep for 1 ms, allowing
// the hidden FreeRTOS Idle task to run. Without this breathing room, the core
// would stall, and the hardware watchdog would reboot the board due to a panic.
// /
// Il setup del dual-core scarica cicli preziosi. Tuttavia, il vTaskDelay(1) 
// è essenziale architettonicamente: costringe il task a dormire 1 ms permettendo 
// al task Idle nascosto di FreeRTOS di girare. Senza questo respiro, il Core si 
// bloccherebbe e l'Hardware Watchdog riavvierebbe la scheda in panic.

// =======[ESP32_PORT]======= DUAL-CORE MANAGEMENT FOR ESP32 USING FREERTOS / GESTIONE DUAL CORE PER ESP32 CHE USA FREERTOS (INIZIALIZZAZIONE)
#if defined(ARDUINO_ARCH_ESP32) && defined(DUAL_CORE)
    void setup1();
    void loop1();
    TaskHandle_t task_loop1;
    void esploop1(void* pvParameters) {
        setup1();
        for (;;) {
            loop1();
            // Blocca questo task per 1 millisecondo (o 1 tick).
            // Questo permette all'Idle Task (priorità 0) di girare, 
            // nutrire il Watchdog e pulire il sistema.
            vTaskDelay(pdMS_TO_TICKS(1));
        }
    }
#endif
// ======[ESP32_PORT]====== DUAL-CORE MANAGEMENT FOR ESP32 USING FREERTOS / FINE GESTIONE DUAL CORE ESP32 (FINE INIZIALIZZAZIONE)

// Buttons to hold at boot (1.5 s) to also serve the App over WiFi (web
// configuration mode). It works with the dongle too: the access point joins
// the channel of the ESP-NOW link. / Tasti da tenere premuti all'avvio (1,5 s)
// per servire l'App anche via WiFi: funziona anche con il dongle, l'access
// point si aggancia al canale del collegamento ESP-NOW.

#define FIRMWARE_COMBO_BUTTON_1 OF_Prefs::pins[OF_Const::btnTrigger]
#define FIRMWARE_COMBO_BUTTON_2 OF_Prefs::pins[OF_Const::btnGunA]

#define WEBCONFIG_COMBO_BUTTON_1 OF_Prefs::pins[OF_Const::btnGunB]
#define WEBCONFIG_COMBO_BUTTON_2 -1

static const uint8_t BOOT_FLAG_NORMAL   = 0b00; // 0
static const uint8_t BOOT_FLAG_FIRMWARE = 0b01; // 1
static const uint8_t BOOT_FLAG_WEBAPP   = 0b10; // 2
// Se sono validi entrambi, il risultato sarà 0b11 (cioè 3)

// Reads a button pin as Poll() does, inverted when its input is set as normally closed.
static int ReadButtonPin(const int pin)
{
    for(unsigned int i = 0; i < ButtonCount; ++i)
        if(LightgunButtons::ButtonDesc[i].pin == pin)
            return digitalRead(pin) ^ ((LightgunButtons::invertMask >> i) & 1);
    return digitalRead(pin);
}

static uint8_t GetBootModeHeld(const int fwPin1, const int fwPin2, 
                               const int webPin1, const int webPin2, 
                               const unsigned long holdMs)
{
    bool checkFw = (fwPin1 >= 0 || fwPin2 >= 0);
    bool checkWeb = (webPin1 >= 0 || webPin2 >= 0);

    if (!checkFw && !checkWeb) return BOOT_FLAG_NORMAL;

    delay(50);
    const unsigned long holdStart = millis();

    while ((millis() - holdStart) < holdMs) {
        
        if (checkFw) {
            if ((fwPin1 >= 0 && ReadButtonPin(fwPin1) != LOW) || 
                (fwPin2 >= 0 && ReadButtonPin(fwPin2) != LOW)) {
                checkFw = false;
            }
        }

        if (checkWeb) {
            if ((webPin1 >= 0 && ReadButtonPin(webPin1) != LOW) || 
                (webPin2 >= 0 && ReadButtonPin(webPin2) != LOW)) {
                checkWeb = false;
            }
        }

        if (!checkFw && !checkWeb) return BOOT_FLAG_NORMAL;

        delay(10);
    }

    uint8_t result = BOOT_FLAG_NORMAL;
    
    if (checkFw)  result |= BOOT_FLAG_FIRMWARE; // Aggiunge il flag Firmware
    if (checkWeb) result |= BOOT_FLAG_WEBAPP;   // Aggiunge il flag WebApp
    
    // Ritorna lo stato puro: può essere 0 (nessuno), 1 (FW), 2 (Web) o 3 (Entrambi)
    return result; 
}

static void CheckBootRequests()
{
    uint8_t bootResult = GetBootModeHeld(
        FIRMWARE_COMBO_BUTTON_1, FIRMWARE_COMBO_BUTTON_2,
        WEBCONFIG_COMBO_BUTTON_1, WEBCONFIG_COMBO_BUTTON_2,
        1500UL
    );

    // Se metti prima FIRMWARE, vince Firmware. 
    // Se un domani vuoi dare precedenza alla WEBAPP, basta invertire questi due blocchi!
    if (bootResult & BOOT_FLAG_FIRMWARE) {
        FW_Common::RebootToBootloader();
    } 
    else if (bootResult & BOOT_FLAG_WEBAPP) {
        OF_WebConfigModeActive = true;
    }
}

// Sets up the environment
void setup() {

    #if defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_USB_NCM)
        Serial_OpenFIRE_Stream = &OpenFIREUsbSerial();
    #endif

    // ======== [ESP32_PORT] =========== X AVVIO DUAL CORE ESP32 =================================== 
    #if defined(ARDUINO_ARCH_ESP32) && defined(DUAL_CORE)
        #define STACK_SIZE_SECOND_CORE 4096 // stack size
        #define PRIORITY_SECOND_CORE 1      // priority task
        xTaskCreatePinnedToCore(
        esploop1,                           // Task function
        "loop1",                            // name of task
        STACK_SIZE_SECOND_CORE,             // Stack size of task
        NULL,                               // parameter of the task
        PRIORITY_SECOND_CORE,               // priority of the task
        &task_loop1,                        // Task handle to keep track of created task
        !ARDUINO_RUNNING_CORE);             // pin task to core 0
    #endif
    // ======= [ESP32_PORT] ========= FINE X AVVIO DUAL CORE ESP32 =================================

    // ===================================================================================
    // HARDWARE FAILSAFES (I2C & ADC)
    // ===================================================================================
    // The physical stability of various hardware (Arduino clones, long wiring) is unpredictable. 
    // I2C timeouts prevent infinite bus hangs. GPIO pins held high
    // compensate for known quirks of specific boards (e.g., stabilizing the Pico's LDO).
    // /
    // La stabilità fisica dell'hardware vario (cloni Arduino, cablaggi lunghi) è imprevedibile.
    // I timeout I2C prevengono blocchi infiniti del bus. I pin GPIO tenuti alti 
    // compensano quirk noti di board specifiche (es. stabilizzare l'LDO del Pico).

    // In case some I2C devices deadlock the program
    // (can happen due to bad pin mappings)
    
    Wire.setTimeout(100);
    Wire1.setTimeout(100);
    
  
    #ifdef ARDUINO_ADAFRUIT_ITSYBITSY_RP2040
        // SAMCO 1.1 needs Pin 5 normally HIGH for the camera
        pinMode(14, OUTPUT);
        digitalWrite(14, HIGH);
    #endif // ARDUINO_ADAFRUIT_ITSYBITSY_RP2040
    #ifdef ARDUINO_RASPBERRY_PI_PICO
        // Pull switching regulator pin high to stabilize reads from ADC (analog pins)
        pinMode(23, OUTPUT);
        digitalWrite(23, HIGH);
    #endif

    // ===================================================================================
    // ADC HARDWARE OVERRIDE (Prevents future bugs if library defaults change) / FORZATURA HARDWARE ADC (Previene futuri bug se cambiano i default di libreria)
    // ===================================================================================
    #if defined(ARDUINO_ARCH_ESP32) && defined(USES_ANALOG)
        
        // Sets the ADC to 12-bit (0-4095 scale). 
        // Vital: all constants (e.g., center at 2048) and formulas depend on this. 
        // /
        // Fissa l'ADC a 12-bit (scala 0-4095). 
        // Vitale: tutte le costanti (es. centro a 2048) e le formule dipendono da questo.
        analogReadResolution(12); 
    
        // Fissa l'attenuazione a 11dB (misura fino a ~3.1V).
        // Vitale: impedisce che l'ADC saturi a tensioni basse, garantendo
        // l'escursione totale del joystick e la corretta lettura del TMP36.
        analogSetAttenuation(ADC_11db);
        
    #endif // defined(ARDUINO_ARCH_ESP32) && defined(USES_ANALOG)


    // ===================================================================================
    // DATA INTEGRITY & PROFILING / DATA INTEGRITY & PROFILAZIONE
    // ===================================================================================
    // A corrupted EEPROM (or file system) can load impossible offset values,
    // breaking the IR tracking calculations. This block acts as a "sanitizer,"
    // forcing a fallback to safe values ​​before causing the software to crash.
    // /
    // Una EEPROM (o File System) corrotta può caricare valori di offset impossibili, 
    // distruggendo la matematica del tracking IR. Questo blocco agisce come "Sanitizer", 
    // forzando il fallback a valori sicuri prima che il software possa crashare.

    // Init pins array, and OFPresets for later load ops
    OF_Prefs::LoadPresets();
    
    if(OF_Prefs::InitFS() == OF_Prefs::Error_Success) {
        //OF_Prefs::ResetPreferences(); // ============ Format the file system / FORMATTA IL FILE SYSTEM =================================
        OF_Prefs::LoadProfiles();
    
        // Profile sanity checks
        // resets offsets that are wayyyyy too unreasonably high
        for(int i = 0; i < PROFILE_COUNT; ++i) {
            if(OF_Prefs::profiles[i].topOffset >= 32768     || OF_Prefs::profiles[i].topOffset <= -32768 ||
               OF_Prefs::profiles[i].bottomOffset >= 32768  || OF_Prefs::profiles[i].bottomOffset <= -32768 ||
               OF_Prefs::profiles[i].rightOffset >= 32768   || OF_Prefs::profiles[i].rightOffset <= -32768 ||
               OF_Prefs::profiles[i].leftOffset >= 32768    || OF_Prefs::profiles[i].leftOffset <= -32768) {
                OF_Prefs::profiles[i].topOffset = 0;
                OF_Prefs::profiles[i].bottomOffset = 0;
                OF_Prefs::profiles[i].leftOffset = 0;
                OF_Prefs::profiles[i].rightOffset = 0;
            }
        
            if(OF_Prefs::profiles[i].irSens > OpenFIRECamera::Sensitivity_Max)
                OF_Prefs::profiles[i].irSens = OpenFIRECamera::Sensitivity_Default;

            if(OF_Prefs::profiles[i].runMode >= FW_Const::RunMode_Count)
                OF_Prefs::profiles[i].runMode = FW_Const::RunMode_Normal;
        }

        // if selected profile is out of range, fallback to a default instead.
        if(OF_Prefs::currentProfile >= PROFILE_COUNT)
            OF_Prefs::currentProfile = 0;

        // set the run mode
        if(OF_Prefs::profiles[OF_Prefs::currentProfile].runMode < FW_Const::RunMode_Count)
            FW_Common::runMode = (FW_Const::RunMode_e)OF_Prefs::profiles[OF_Prefs::currentProfile].runMode;

        OF_Prefs::Load();
        
        #if defined(OPENFIRE_WIRELESS_ENABLE) && defined(ARDUINO_ARCH_ESP32)
            
            if (OF_Prefs::LoadLastDongleWireless(lastDongleAddress, &lastDongleChannel) == OF_Prefs::Error_Success) lastDongleSave = true;
                else lastDongleSave = false;
            
            if (OF_Prefs::LoadLastPedalWireless(lastPedalAddress, &lastPedalChannel) == OF_Prefs::Error_Success) lastPedalSave = true;
                else lastPedalSave = false;

        #endif // defined(OPENFIRE_WIRELESS_ENABLE) && defined(ARDUINO_ARCH_ESP32)
        
    } else Serial.printf("%c%c (No Storage Available)", OF_Const::sError, (char)OF_Prefs::Error_NoStorage);
    
    

// ===================================================================================
// DYNAMIC USB IDENTITY (SPOOFING/SHADOWING) / IDENTITA' DINAMICA USB (SPOOFING SHADOWING)
// ===================================================================================
// We prepare the peripheral's identity. If in Wireless mode, this data
// will be sent to the Dongle so it can impersonate this specific gun.
// If using a cable, we will configure our local TinyUSB with these same parameters.
// /
// Prepariamo l'identità della periferica. Se siamo in modalità Wireless, questi 
// dati verranno inviati al Dongle affinché possa fingersi questa specifica pistola. 
// Se siamo via Cavo, configureremo il nostro TinyUSB locale con questi stessi parametri.

    // ===== [ESP32_PORT] transmit data wirelessly to the dongle / per trasmettere i dati wireless al dongle ========
    #if defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_WIRELESS_ENABLE)
        strncpy(usb_data_wireless.deviceManufacturer,MANUFACTURER_NAME,sizeof(usb_data_wireless.deviceManufacturer));
        strncpy(usb_data_wireless.deviceName,DEVICE_NAME, sizeof(usb_data_wireless.deviceName)); // change / cambia
        usb_data_wireless.deviceVID = DEVICE_VID;
        #ifdef PLAYER_NUMBER
            usb_data_wireless.devicePID = PLAYER_NUMBER; // change / cambia
            usb_data_wireless.devicePlayer = PLAYER_NUMBER;
        #else
            usb_data_wireless.devicePID = 1; //PLAYER 1 DEFAULT
            usb_data_wireless.devicePlayer = 1; // PLAYER 1 DEFAULT
        #endif // PLAYER_NUMBER
        usb_data_wireless.channel = espnow_wifi_channel;
    #endif // defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_WIRELESS_ENABLE)
    // ===============================================================

 
    // We're setting our custom USB identifiers, as defined in the configuration area!
    #ifdef USE_TINYUSB
        // Initializes TinyUSB identifier
        if (!TinyUSBDevice.isInitialized()) { // [ESP32_PORT] Added... it worked anyway, but this way is safer... it's definitely needed for the ESP32 when using a library that isn't integrated into the core. / aggiunto ..funzionava lo stesso, ma così è più sicuro .. sicuramente serve per Esp32 con libreria non integrfata nel core
            TinyUSBDevice.begin(0);
        }
        // Values are pulled from EEPROM values that were loaded earlier in setup()
        TinyUSBDevice.setManufacturerDescriptor(MANUFACTURER_NAME);

        if(OF_Prefs::usb.devicePID) {
            TinyUSBDevice.setID(DEVICE_VID, OF_Prefs::usb.devicePID);
            #if defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_WIRELESS_ENABLE)
                usb_data_wireless.devicePID = OF_Prefs::usb.devicePID;
                usb_data_wireless.devicePlayer = OF_Prefs::usb.devicePID;
            #endif // defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_WIRELESS_ENABLE)    
            if(OF_Prefs::usb.deviceName[0] == '\0')
                 TinyUSBDevice.setProductDescriptor(DEVICE_NAME);
            else {
                TinyUSBDevice.setProductDescriptor(OF_Prefs::usb.deviceName);
                #if defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_WIRELESS_ENABLE)
                    strncpy(usb_data_wireless.deviceName, OF_Prefs::usb.deviceName, sizeof(usb_data_wireless.deviceName));
                #endif // defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_WIRELESS_ENABLE)    
            }
        } else {
            TinyUSBDevice.setProductDescriptor(DEVICE_NAME);
            TinyUSBDevice.setID(DEVICE_VID,
            #ifdef PLAYER_NUMBER
            PLAYER_NUMBER
            #else
            1
            #endif // PLAYER_NUMBER
            );
        }
        
        #if defined(ARDUINO_ARCH_ESP32)
        {
            // Adds the USB port description's serial number so that the same COM port is always mapped for each lightgun.
            // Formats the byte array into a hexadecimal string.
            // /
            // Aggiunge il serial number della descrizione della porta USB in modo che venga mappata sempre la stessa COM per ogni lightgun
            // Formatta l'array di byte in una stringa esadecimale.
            uint8_t mac_esp_interface[6];
            esp_err_t err_mac = esp_read_mac(mac_esp_interface, ESP_MAC_WIFI_STA);
            if (err_mac == ESP_OK) {
                static char serialNumber[13]; 
                snprintf(serialNumber, sizeof(serialNumber), "%02X%02X%02X%02X%02X%02X", MAC2STR(mac_esp_interface));
                TinyUSBDevice.setSerialDescriptor(serialNumber);
            }
        }
        #endif // ARDUINO_ARCH_ESP32

#endif //USE_TINYUSB

// ====== [ESP32_PORT] ==== initialize camera before the connection / questo blocco per opportunità è spostato sopra prima della connessione =======

    // this is needed for both customs and builtins, as defaults are all uninitialized
    FW_Common::UpdateBindings(true);

    /*FW_Common::FeedbackSet();*/

    FW_Common::CameraSet();

    // initialize buttons & feedback devices
    FW_Common::buttons.Begin();
    FW_Common::FeedbackSet();

    // Output the user chose for startup. Set before the first SetMode(), so the
    // display shows the right one straight away.
    FW_Common::ApplyBootOutputMode();

    #ifdef LED_ENABLE
        OF_RGB::LedInit();
    #endif // LED_ENABLE
// ====== [ESP32_PORT] ==== End initialize camera before the connection / fine del blocco che per opportunità è spostato sopra prima della connessione =======

CheckBootRequests();
#if defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_USB_NCM)
    // Boot choice is final: compose HID + CDC or HID + NCM, then enumerate.
    // USB can enumerate while the existing analog calibration takes place.
    OpenFIREUsbBegin(OF_WebConfigModeActive, POLL_RATE);
    Serial_OpenFIRE_Stream = &OpenFIREUsbSerial();
#endif

// ===================================================================================
// EMPIRICAL HARDWARE CALIBRATION OF ANALOG STICKS / CALIBRAZIONE EMPIRICA HARDWARE DEGLI STICK ANALOGICI
// ===================================================================================
// Instead of relying on hardcoded deadzone values ​​(which vary due to potentiometer
// wear, mechanical spring issues, or manufacturing tolerances), we pause the system
// for 2 seconds at startup. We physically record the background "noise" of the stick
// at rest to dynamically establish a center point and custom safety limits.
// /
// Invece di affidarci a valori di deadzone hardcodati (che variano per usura 
// dei potenziometri, molla meccanica o tolleranze di fabbrica), blocchiamo il sistema 
// per 2 secondi all'avvio. Registriamo fisicamente il "rumore" di fondo dello stick 
// a riposo per stabilire un centro e limiti di sicurezza personalizzati dinamicamente.

    // ===================================================================================
    // [ESP32_PORT] == CODE TO CALIBRATE STICK TO CENTER POSITION / CODICE PER CALIBRARE LEVETTA STICK IN POSIZIONE CENTRALE =============
    // ===================================================================================
    #if defined(ARDUINO_ARCH_ESP32) && defined(USES_ANALOG)   // perform only for ESP32; leave RP2040 using original handling / la facciamo solo per ESP32 e lasciamo RP2040 come gestione originale

    // ======== perform calibration only if the analog stick is configured on GPIOs / fai la calibrazione solo se lo stick analogico è configurato nei gpio
    if(OF_Prefs::pins[OF_Const::analogX] >= 0 && OF_Prefs::pins[OF_Const::analogY] >= 0 &&
           OF_Prefs::pins[OF_Const::analogX] != OF_Prefs::pins[OF_Const::analogY]) {

    #ifdef USES_DISPLAY
        unsigned long lastChange = 0;
        int8_t currentIndex = 0;
        int8_t direzione = 1;
        const char* word = "...CALIBRATION...";
        const uint8_t baseX = 10;
        const uint8_t baseY = 2;
        const uint8_t charWidth = 6;
        uint8_t len_word;
    if(display_OLED != nullptr) {    
        display_OLED->setCursor(baseX, baseY);
        display_OLED->setTextSize(1);
        display_OLED->setTextColor(WHITE, BLACK);
        display_OLED->fillRect(0, 0, 128, 16, BLACK);
        display_OLED->drawFastHLine(0, 15, 128, WHITE);
        display_OLED->print(word);
        display_OLED->display();
        len_word=strlen(word);
    }
    #endif // USES_DISPLAY
    
    uint16_t analogValueX;
    uint16_t analogValueY;
       
    unsigned long startTime = millis();
    while ((millis()-startTime) < 2000) // 2000
    {
        analogValueX = analogRead(OF_Prefs::pins[OF_Const::analogX]);
        analogValueY = analogRead(OF_Prefs::pins[OF_Const::analogY]);
        if (analogValueX > ANALOG_STICK_DEADZONE_X_MAX) ANALOG_STICK_DEADZONE_X_MAX = analogValueX;
        if (analogValueX < ANALOG_STICK_DEADZONE_X_MIN) ANALOG_STICK_DEADZONE_X_MIN = analogValueX;
        if (analogValueY > ANALOG_STICK_DEADZONE_Y_MAX) ANALOG_STICK_DEADZONE_Y_MAX = analogValueY;
        if (analogValueY < ANALOG_STICK_DEADZONE_Y_MIN) ANALOG_STICK_DEADZONE_Y_MIN = analogValueY;

        #ifdef USES_DISPLAY
        if(display_OLED != nullptr) {
            if (millis() - lastChange > 50) {
                display_OLED->setTextColor(BLACK, BLACK);
                display_OLED->setCursor(baseX + (currentIndex * charWidth), baseY);
                display_OLED->write(word[currentIndex]);
                if ((currentIndex > 0) && (currentIndex < (len_word-1)))  {
                    display_OLED->setCursor(baseX + ((currentIndex-direzione) * charWidth), baseY);
                    display_OLED->setTextColor(WHITE, BLACK); 
                    display_OLED->write(word[currentIndex-direzione]);
                }
                display_OLED->display();
                currentIndex = currentIndex + direzione;
                if ((currentIndex == (len_word-1)) || (currentIndex == 0)) direzione *= -1;
                lastChange = millis();
            }
        }
        #endif // USES_DISPLAY
    }
    #ifdef USES_DISPLAY
        FW_Common::OLED.TopPanelUpdate(" CALIBRATION READY "); 
    #endif //USES_DISPLAY

    // ===================================================================================
    // CALCULATE MECHANICAL CENTER / CALCOLO DEL CENTRO MECCANICO PURO
    // ===================================================================================
    // The center must be calculated NOW, based solely on raw spring noise.
    // /
    // Il centro va calcolato ORA, basandosi solo sul rumore grezzo della molla.

    ANALOG_STICK_DEADZONE_X_CENTER = (ANALOG_STICK_DEADZONE_X_MIN + ANALOG_STICK_DEADZONE_X_MAX) / 2; 
    ANALOG_STICK_DEADZONE_Y_CENTER = (ANALOG_STICK_DEADZONE_Y_MIN + ANALOG_STICK_DEADZONE_Y_MAX) / 2; 
    
    // Tolerance expansion (deadzone buffer) to absorb minor mechanical bounce
    // Tolerance expansion with PROTECTION (Clamping)
    // Subtract/Add 400 but force the result to stay within the 0-4095 range
    // /
    // Espansione di tolleranza (buffer zona morta) per assorbire piccoli rimbalzi meccanici   
    // Espansione di tolleranza con PROTEZIONE (Clamping)
    // Sottraiamo/Aggiungiamo 400 ma forziamo il risultato a rimanere nel recinto 0-4095
    int buffer = 400; 
    ANALOG_STICK_DEADZONE_X_MIN = constrain((int)ANALOG_STICK_DEADZONE_X_MIN - buffer, 0, 4095);
    ANALOG_STICK_DEADZONE_X_MAX = constrain((int)ANALOG_STICK_DEADZONE_X_MAX + buffer, 0, 4095);
    ANALOG_STICK_DEADZONE_Y_MIN = constrain((int)ANALOG_STICK_DEADZONE_Y_MIN - buffer, 0, 4095);
    ANALOG_STICK_DEADZONE_Y_MAX = constrain((int)ANALOG_STICK_DEADZONE_Y_MAX + buffer, 0, 4095);

    }

    #endif
    // ===================================================================================
    // [ESP32_PORT] == FINE CODICE CALIBRAZIONE STICK ========================================
    // ===================================================================================

// ===================================================================================================================

// ===================================================================================
// CONNECTION ROUTING: WIRED (USB) VS WIRELESS (ESP-NOW)
// ===================================================================================
// Upon boot, the system waits ~1000ms to determine if it is connected to a PC via cable.
// If the USB host mounts the device, the Lightgun selects the physical serial port.
// Otherwise, it interprets the absence of a host as "Battery Mode,"
// disabling the local USB driver and activating the ESP-NOW radio to connect to the dongle.
// /
// Al boot, il sistema attende ~1000ms per capire se è connesso via Cavo a un PC.
// Se l'Host USB monta il dispositivo, la Lightgun sceglierà la porta Seriale fisica. 
// In caso contrario, interpreterà l'assenza di host come "Modalità Batteria", 
// disattivando il driver USB locale e accendendo la radio ESP-NOW per agganciarsi al Dongle.

#ifdef USE_TINYUSB
    #if defined(ARDUINO_RASPBERRY_PI_PICO_W) && defined(ENABLE_CLASSIC)
        // is VBUS (USB voltage) detected?
        if(digitalRead(34) || true) { // [ESP32_PORT] digitalRead(34) doesn't work well and in my opinion it's not a correct method. / digitalRead(34) non funziona bene ed a mio parere non è un metodo corretto
            // If so, we're connected via USB, so initializing the USB devices chunk.
            TinyUSBDevices.begin(POLL_RATE); // [ESP32_PORT] inserted this in place of the one below. / inserito questo al posto di quello sotto
            // TUSBDeviceSetup.begin(1); // [ESP32_PORT] removed, not yet complete transition. / tolto ancora non fatta completa transizione
            // wait until device mounted
            while(!USBDevice.mounted()) { yield(); }
            Serial.begin(9600);
            Serial.setTimeout(0);
            Serial_OpenFIRE_Stream = &Serial; // [ESP32_PORT] added by Alessandro / inserito da me
        } else {
            // Else, we're on batt, so init the Bluetooth chunks.
            if(OF_Prefs::usb.deviceName[0] == '\0')
                TinyUSBDevices.beginBT(DEVICE_NAME, DEVICE_NAME);
            else TinyUSBDevices.beginBT(OF_Prefs::usb.deviceName, OF_Prefs::usb.deviceName);
        }   
    #elif defined(ARDUINO_ARCH_RP2040) // [ESP32_PORT] inserted to maintain legacy code / inserito per mantenere vecchio codice
        // Initializing the USB devices chunk.
        TinyUSBDevices.begin(POLL_RATE);
        // wait until device mounted
        while(!USBDevice.mounted()) { yield(); }
        Serial.begin(9600);   // 9600 = 1ms data transfer rates, default for MAMEHOOKER COM devices.
        Serial.setTimeout(0);
        Serial_OpenFIRE_Stream = &Serial; // [ESP32_PORT] added by Alessandro / inserito da me
    #else // [ESP32_PORT] added by Alessandro / inserito da me // ARDUINO_ARCH_ESP32
    
    //////////////////////////////////////////////////////////////////////////////////////////////////////////
    // === [ESP32_PORT] === New USB initialization or wireless connection management / NUOVA GESTIONE INIZIALIZZAIZONE USB O CONNESSIONE WIRELESS ==================== //
    //////////////////////////////////////////////////////////////////////////////////////////////////////////

    #if !defined(OPENFIRE_USB_NCM)
        TinyUSBDevices.begin(POLL_RATE);
    #endif
    #if defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_WIRELESS_ENABLE)   // IF WIRELESS / SE WIRELESS
        #define MILLIS_TIMEOUT  1000 //1 second / 1 secondi
        unsigned long lastMillis = millis ();
        
        // FASE 1: Aspettiamo fino a 1 secondo. Se il dispositivo viene montato, o se il bus       
        // si "sveglia" (suspended diventa false, segno inequivocabile che c'è un host PC), usciamo.
        while ((millis () - lastMillis <= MILLIS_TIMEOUT) && (!TinyUSBDevice.mounted()) && TinyUSBDevice.suspended()) { yield(); }
        
        // FASE 2: Se abbiamo scoperto che c'è un PC attaccato (!suspended), aspettiamo con molta più 
        // calma che Windows finisca i suoi comodi per l'enumerazione (fino a 4 secondi aggiuntivi).
        if (!TinyUSBDevice.suspended()) {
             unsigned long pcWaitMillis = millis();
             while ((millis() - pcWaitMillis <= 4000) && !TinyUSBDevice.mounted()) { 
                 yield(); 
             }
        }

        // FASE 3: Solo se alla fine di tutto NON siamo montati, avviamo il wireless.
        if (!TinyUSBDevice.mounted()) {
            // EN: Transmit power saved in the settings, used by begin() and by the standby that turns
            //     the radio back on. Only the listed levels: anything else means the default.
            //     The build flag OPENFIRE_ESPNOW_WIFI_POWER, when given, forces its own value instead.
            // IT: Potenza di trasmissione salvata nelle impostazioni, usata da begin() e dallo standby
            //     quando riaccende la radio. Solo i livelli in lista: ogni altro valore vale il predefinito.
            //     Il flag di compilazione OPENFIRE_ESPNOW_WIFI_POWER, se messo, forza invece il suo valore.
            #ifndef OPENFIRE_ESPNOW_WIFI_POWER
            espnow_wifi_power = OF_Const::espnowTxPowerDefault;
            for(const int choice : OF_Const::espnowTxPowerChoices)
                if(OF_Prefs::settings[OF_Const::espnowTxPower] == (uint32_t)choice) espnow_wifi_power = (uint8_t)choice;
            #endif // OPENFIRE_ESPNOW_WIFI_POWER
            SerialWireless.init_wireless();
            SerialWireless.begin();
            if (lastDongleSave) {
                // Try connecting to the previous dongle by sending the CHECK_CONNECTION packet. / PROVA A CONNETTERTI AL PRECEDENTE DONGLE INVIANDO IL PACCHETTO CHECK_CONNECTION
                if (SerialWireless.connection_gun_at_last_dongle()) {
                } else {
                    SerialWireless.connection_gun();
                }
            }
            else {
                SerialWireless.connection_gun();
            }
        }
    #endif // OPENFIRE_WIRELESS_ENABLE

    while(!TinyUSBDevice.mounted() && !TinyUSBDevices.onBattery) { yield();}


    // Execution reaches this point only if the USB has been connected or a wireless connection has been negotiated and established. / arriva qui solo se e' stato connesso l'usb o e' stata negoziata e stabilita una connessione wireless
    #if defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_WIRELESS_ENABLE)
        #ifdef USES_DISPLAY
            FW_Common::OLED.TopPanelUpdate("  !! LINK READY !! "); 
            vTaskDelay(pdMS_TO_TICKS(1000));
        #endif //USES_DISPLAY
    #endif // defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_WIRELESS_ENABLE)

    if (TinyUSBDevice.mounted()) {
        #if !defined(OPENFIRE_USB_NCM)
        Serial.begin(9600);
        Serial.setTimeout(0);
        #endif
        #if defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_WIRELESS_ENABLE)
            if (TinyUSBDevices.onBattery) {  // in the unlikely event that the USB is mounted at the exact moment the wireless connection is established / nel caso incredibile che l'USB sia montato nel momnto esatto in cui è stata stabilita connessione wireless
                TinyUSBDevices.onBattery = false;
            }
            if (TinyUSBDevices.wireless_mode != WIRELESS_MODE::NONE_WIRELESS) SerialWireless.end();
        #endif 
        Serial_OpenFIRE_Stream = & Serial;

    }  
    #if defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_WIRELESS_ENABLE)
    else {     
        if (!lastDongleSave || 
            (lastDongleSave && (!(memcmp(lastDongleAddress, peerAddress,6) == 0) || !(lastDongleChannel == espnow_wifi_channel)))) OF_Prefs::SaveLastDongleWireless(peerAddress, &espnow_wifi_channel);
        
        // Close any USB-related items if they need to be closed
        // Preserves memory and prevents USB core errors when not physically connected.
        // /
        // CHIUDI TUTTO CIO' CHE E' USB SE E' DA CHIUDERE
        // Salvaguarda la memoria e previene errori del core USB quando non è connesso fisicamente.
        #if defined(OPENFIRE_USB_NCM)
            OpenFIREUsbDetach(); // Do not rewrite descriptors while USB is running.
        #else
            TinyUSBDevice.clearConfiguration();
            TinyUSBDevice.detach();
        #endif
        
        Serial_OpenFIRE_Stream = &SerialWireless;

        // ===== WIRELESS PEDAL MANAGEMENT / GESTIONE DEL PEDALE WIRELESS =====
        // Without a pin the pedal can only be wireless, and looking for one costs about
        // nine seconds at every start: it is done only when the user asked for it.
        if((OF_Prefs::pins[OF_Const::btnPedal] == -1) && (OF_Prefs::pins[OF_Const::btnPedal2] == -1) &&
           OF_Prefs::toggles[OF_Const::pedalWireless]) {
            if (lastPedalSave && (lastPedalChannel == espnow_wifi_channel)) {
                if (!SerialWireless.connection_gun_at_last_pedal()) SerialWireless.connection_gun_at_pedal();
            } else SerialWireless.connection_gun_at_pedal();
        }
        else {
            // sends a signal to the dongle indicating that the PEDAL procedure is complete / invia segnale al dongle che la procedura del PEDAL è completa
              SerialWireless.tx_gun_at_dongle_pedal_ready();
        }
        
        // Saves the last connected pedal. / salva l'ultimo pedale connesso
        if (TinyUSBDevices.is_pedal_wireless && (!lastPedalSave || 
            (lastPedalSave && (!(memcmp(lastPedalAddress, peerAddress_pedal,6) == 0) || !(lastPedalChannel == espnow_wifi_channel))))) OF_Prefs::SaveLastPedalWireless(peerAddress_pedal, &espnow_wifi_channel);
  
        // ===== END WIRELESS PEDAL MANAGEMENT / FINE GESTIONE DEL PEDALE =====

    }
    #endif

    // ===================================================================================
    // === [ESP32_PORT] === END USB initialization or wireless connection setup / FINE NUOVA GESTIONE INIZIALIZZAIZONE USB O CONNESSIONE WIRELESS
    // ===================================================================================
    #endif
#endif //USE_TINYUSB

    // EN: SCOPE on the UART (only ESP32-S3 with its two pins set): from here every Present of the SCOPE gets the player.
    // IT: SCOPE sulla UART (solo ESP32-S3 con i suoi due pin impostati): da qui ogni Presente dello SCOPE riceve il giocatore.
    OF_Scope::Begin();

    // Restores the top part of the display to its original state. / ripristina la parte superiore del diplay come in originale
    #ifdef ARDUINO_ARCH_ESP32
    #ifdef USES_DISPLAY
        FW_Common::OLED.ScreenModeChange(ExtDisplay::ScreenMode_e::Screen_None);
    #endif // USES_DISPLAY
    #endif //ARDUINO_ARCH_ESP32


    // ================== avvia webapp ======================
    // Web configuration mode (access point + WebSocket), requested by holding B at
    // startup: CheckBootRequests() sets OF_WebConfigModeActive.
    // It works both on the cable and with the dongle: WebApp_Init() uses a fixed
    // channel when the radio is free, and the channel of the ESP-NOW link (dongle
    // or wireless pedal) when that link is already using it.
    // /
    // Modalita' di configurazione web (access point + WebSocket), richiesta tenendo
    // premuto B all'avvio: CheckBootRequests() imposta OF_WebConfigModeActive.
    // Funziona sia via cavo sia con il dongle:
    // WebApp_Init() usa un canale fisso quando la radio e' libera e il canale del
    // collegamento ESP-NOW (dongle o pedale wireless) quando e' gia' in uso.
    
    if (OF_WebConfigModeActive) {
        WebApp_Init();
    }
    
// ===================================================================================
// POLYMORPHIC I/O: THE VIRTUAL SERIAL PORT TRICK / IL TRUCCO DELLA SERIALE VIRTUALE
// ===================================================================================
// Architecture for backward compatibility. By redefining the `Serial` macro
// to point to our dereferenced stream (*Serial_OpenFIRE_Stream), the entire
// legacy codebase (originally designed for wired USB) can use `Serial.print`
// and `Serial.write` as usual. Data will be routed via cable or network
// (ESP-NOW) depending on the outcome of the prior negotiation.
// /
// Architettura per retrocompatibilità. Ridefinendo la macro `Serial` per 
// puntare al nostro stream dereferenziato (*Serial_OpenFIRE_Stream), l'intera codebase 
// legacy (nata per USB wired) può usare `Serial.print` e `Serial.write` come sempre. 
// I dati verranno instradati via Cavo o via Rete (ESP-NOW) a seconda 
// dell'esito della negoziazione precedente.

    // ===================================================================================
    // === [ESP32_PORT] ===
    // ===================================================================================
    
    #ifdef OPENFIRE_WIRELESS_ENABLE
        #ifdef Serial
            #undef Serial
        #endif
        #define Serial (*Serial_OpenFIRE_Stream)
    #endif // OPENFIRE_WIRELESS_ENABLE
    
    // ===================================================================================
    // === [ESP32_PORT] ===
    // ===================================================================================


    // AbsMouse5.init(true); // [ESP32_PORT] removed for the new OpenFire_TinyDevice / rimosso per il mio nuovo OpenFire_TinyDevice

    // IR camera maxes out motion detection at ~300Hz, and millis() isn't good enough

    // Wireless operation introduces overhead. Reducing the IR camera tick rate
    // when on battery (from 5ms to ~15ms) frees up CPU for ESP-NOW, limiting potential system lag; however,
    // I found it works well even at the same frequency used for the wired connection,
    // so I set it to the same value—209Hz, corresponding to approximately 5ms.
    // /
    // L'esecuzione wireless introduce overhead. Ridurre il tick rate della telecamera IR 
    // su batteria (da 5ms a ~15ms) offre più CPU all'ESP-NOW limitando possibili lag di sistema, ma
    // ho riscontrato che funziona comunque bene alla stessa frequenza usata con connessione via cavo,
    // quindi l'ho impostata uguale ovvero 209Hz che corrisponde a circa 5ms
    if (TinyUSBDevices.onBattery) startIrCamTimer(OpenFIRECamera::Profile().fps);  // set to 5ms for wireless too... e.g., 100->10ms, 66->15ms for wireless connection / impostato a 5ms anche per wireless ... es. 100->10ms 66 -> 15ms per connessione wireless
      else startIrCamTimer(OpenFIRECamera::Profile().fps); // 5ms for wired connection / 5ms per connessione via cavo

    // First boot sanity checks; all zeroes are initial config
    if((OF_Prefs::profiles[OF_Prefs::currentProfile].topOffset    == 0 &&
        OF_Prefs::profiles[OF_Prefs::currentProfile].bottomOffset == 0 && 
        OF_Prefs::profiles[OF_Prefs::currentProfile].leftOffset   == 0 &&
        OF_Prefs::profiles[OF_Prefs::currentProfile].rightOffset  == 0)) {

        // This is a first boot! Prompt to start calibration.
        unsigned int timerIntervalShort = 600;
        unsigned int timerInterval = 1000;
        OF_RGB::LedOff();
        unsigned long lastT = millis();
        bool LEDisOn = false;

        #ifdef USES_DISPLAY
            FW_Common::OLED.ScreenModeChange(ExtDisplay::Screen_Init);
        #endif // USES_DISPLAY

        while(!(FW_Common::buttons.pressedReleased == FW_Const::BtnMask_Trigger) || FW_Common::camNotAvailable) {
            // Check and process serial commands, in case user needs to change EEPROM settings.
            if(OF_Serial::AppSerialInputPending())
                OF_Serial::SerialProcessingDocked();
            
            if(FW_Common::gunMode == FW_Const::GunMode_Docked) {
                ExecGunModeDocked();

                // Because the app offers cali options, exit straight to normal runmode
                // if we exited from docking with a setup profile.
                if(!(OF_Prefs::profiles[OF_Prefs::currentProfile].topOffset == 0 &&
                     OF_Prefs::profiles[OF_Prefs::currentProfile].bottomOffset == 0 && 
                     OF_Prefs::profiles[OF_Prefs::currentProfile].leftOffset == 0 &&
                     OF_Prefs::profiles[OF_Prefs::currentProfile].rightOffset == 0)) {
                      FW_Common::SetMode(FW_Const::GunMode_Run);
                      break;
                #ifdef USES_DISPLAY
                } else { FW_Common::OLED.ScreenModeChange(ExtDisplay::Screen_Init);
                #endif // USES_DISPLAY
                }
            }

            FW_Common::buttons.Poll(1);
            FW_Common::buttons.Repeat();

            // LED update:
            if(LEDisOn) {
                unsigned long t = millis();
                if(t - lastT > timerInterval) {
                    OF_RGB::LedOff();
                    LEDisOn = false;
                    lastT = millis();
                }
            } else {
                unsigned long t = millis();
                if(t - lastT > timerIntervalShort) {
                    OF_RGB::LedUpdate(255,125,0);
                    LEDisOn = true;
                    lastT = millis();
                } 
            }
        }

        // skip cali if we're prematurely set to run from the above loop
        // (i.e. cal'd from Desktop)
        if(FW_Common::gunMode != FW_Const::GunMode_Run)
            FW_Common::SetMode(FW_Const::GunMode_Calibration);
    } else {
        // this will turn off the DotStar/RGB LED and ensure proper transition to Run
        FW_Common::SetMode(FW_Const::GunMode_Run);
    }
    OF_Standby::Begin();
}

#ifdef ARDUINO_ARCH_ESP32
void startIrCamTimer(const int &frequencyHz)
{  
    My_timer = timerBegin(1000000);      
    timerAttachInterrupt(My_timer, &esp32s3pwmIrq);
    timerAlarm(My_timer, (uint64_t) 1000000 / frequencyHz, true, 0);
}

void ARDUINO_ISR_ATTR esp32s3pwmIrq(void)
{
    FW_Common::irPosUpdateTick = 1;
}
#endif


#ifdef ARDUINO_ARCH_RP2040
void startIrCamTimer(const int &frequencyHz)
{
    rp2040EnablePWMTimer(0, frequencyHz);
    irq_set_exclusive_handler(PWM_IRQ_WRAP, rp2040pwmIrq);
    irq_set_enabled(PWM_IRQ_WRAP, true);
}

void rp2040EnablePWMTimer(const unsigned int &slice_num, const unsigned int &frequency)
{
    pwm_config pwmcfg = pwm_get_default_config();
    float clkdiv = (float)clock_get_hz(clk_sys) / (float)(65535 * frequency);
    if(clkdiv < 1.0f) {
        clkdiv = 1.0f;
    } else {
        // really just need to round up 1 lsb
        clkdiv += 2.0f / (float)(1u << PWM_CH1_DIV_INT_LSB);
    }
    
    // set the clock divider in the config and fetch the actual value that is used
    pwm_config_set_clkdiv(&pwmcfg, clkdiv);
    clkdiv = (float)pwmcfg.div / (float)(1u << PWM_CH1_DIV_INT_LSB);
    
    // calculate wrap value that will trigger the IRQ for the target frequency
    pwm_config_set_wrap(&pwmcfg, (float)clock_get_hz(clk_sys) / (frequency * clkdiv));
    
    // initialize and start the slice and enable IRQ
    pwm_init(slice_num, &pwmcfg, true);
    pwm_set_irq_enabled(slice_num, true);
}

void rp2040pwmIrq(void)
{
    pwm_hw->intr = 0xff;
    FW_Common::irPosUpdateTick = 1;
}
#endif // ARDUINO_ARCH_RP2040 // [ESP32_PORT] messo qui

#if defined(DEBUG_WIFI_ESPNOW) && defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_WIRELESS_ENABLE) && defined(OPENFIRE_WIRELESS_DEVICE_ESPNOW) && defined(USES_DISPLAY)
// EN: Radio counters on the display, only with -D DEBUG_WIFI_ESPNOW. Run mode, on battery towards the dongle, normal
//     screen (not MiSTer, not MAMEHOOKER). Six text lines between the top panel and the icons, counted since power on:
//       TX <datagrams sent> lost <not acknowledged after the radio retries>
//       rej <refused by esp_now_send(), sent again later> full <packets dropped, transmit queue full>
//       RX <datagrams from the dongle> rxf <datagrams dropped, receive queue full>
//       <dongle signal, dBm: worst/last/best; "--" if nothing for 2 s>
//       PD <datagrams from the pedal>                       (the two pedal lines only once it has sent something)
//       <pedal signal, as above>
//     Recomposed once a second; then at most one changed line per call, only its changed characters: a line is one
//     display page (8 rows), so with LovyanGFX (used on ESP32) one I2C transfer of at most 128 bytes, on this core
//     between two camera frames. Every screen change (ScreenModeChange) draws the lines again.
// IT: Contatori radio sul display, solo con -D DEBUG_WIFI_ESPNOW. Modalita' Run, a batteria verso il dongle, schermata
//     normale (non MiSTer, non MAMEHOOKER). Sei righe di testo tra la barra in alto e le icone, contate dall'accensione:
//       TX <datagrammi inviati> lost <non confermati dopo i tentativi della radio>
//       rej <rifiutati da esp_now_send(), rispediti dopo> full <pacchetti scartati, coda di trasmissione piena>
//       RX <datagrammi dal dongle> rxf <datagrammi scartati, coda di ricezione piena>
//       <segnale del dongle, dBm: peggiore/ultimo/migliore; "--" se niente da 2 s>
//       PD <datagrammi dalla pedaliera>                     (le due righe della pedaliera solo dopo che ha inviato qualcosa)
//       <segnale della pedaliera, come sopra>
//     Ricomposte una volta al secondo; poi al massimo una riga cambiata per chiamata, solo i suoi caratteri cambiati: una
//     riga e' una pagina del display (8 righe), quindi con LovyanGFX (usata su ESP32) un trasferimento I2C di al massimo
//     128 byte, su questo core tra due frame camera. Ogni cambio di schermata (ScreenModeChange) ridisegna le righe.
static void DebugWifiEspNowRssi(char *text, size_t size, const DbgWifiRx_t &rx, const uint32_t now)
{
    const uint32_t count = rx.count;
    if(!count) { snprintf(text, size, "--/--/--"); return; }
    char last[6] = "--";
    if((int32_t)(now - rx.lastMs) < 2000) snprintf(last, sizeof(last), "%d", (int)rx.rssi);
    snprintf(text, size, "%d/%s/%d", (int)rx.rssiMin, last, (int)rx.rssiMax);   // at most / al massimo -128/-128/-128: 14
}
static void DebugWifiEspNowDisplay()
{
    #define DBG_WIFI_LINES 6
    static const uint8_t lineX[DBG_WIFI_LINES] = { 0, 0, 0, 14, 14, 14 };     // after the connection icon / dopo l'icona di connessione
    static const uint8_t lineW[DBG_WIFI_LINES] = { 21, 21, 21, 19, 15, 15 };  // characters, up to the mouse/gamepad icon / caratteri, fino all'icona mouse/gamepad
    static char shown[DBG_WIFI_LINES][22], want[DBG_WIFI_LINES][22];   // on the display (empty = to draw) / sul display (vuota = da disegnare); to show / da mostrare
    static uint32_t lastMs = 0;
    static bool pending = false;                 // a line may differ from the display / una riga puo' differire dal display
    const uint32_t now = millis();
    if(FW_Common::OLED.display == nullptr || FW_Common::OLED.mister || !TinyUSBDevices.onBattery ||
       TinyUSBDevices.wireless_mode != WIRELESS_MODE::ENABLE_ESP_NOW_TO_DONGLE
       #ifdef MAMEHOOKER
       || OF_Serial::serialMode
       #endif // MAMEHOOKER
       ) {
        for(uint8_t i = 0; i < DBG_WIFI_LINES; ++i) shown[i][0] = 0;
        return;
    }
    if(dbgWifiScreenRedrawn) {                   // the screen was cleared / la schermata e' stata cancellata
        dbgWifiScreenRedrawn = false;
        for(uint8_t i = 0; i < DBG_WIFI_LINES; ++i) shown[i][0] = 0;
        lastMs = now - 1000;
    }
    if(!pending && now - lastMs < 1000) return;   // all lines drawn, nothing new / righe tutte disegnate, niente di nuovo
    if(now - lastMs >= 1000) {
        lastMs = now;
        const uint32_t fail = dbgWifiTxFail;
        char text[40];
        for(uint8_t i = 0; i < DBG_WIFI_LINES; ++i) {
            text[0] = 0;
            switch(i) {
            case 0: snprintf(text, sizeof(text), "TX %lu lost %lu", (unsigned long)(dbgWifiTxOk + fail), (unsigned long)fail); break;
            case 1: snprintf(text, sizeof(text), "rej %lu full %lu", (unsigned long)dbgWifiSendErr, (unsigned long)dbgWifiTxQueueFull); break;
            case 2: snprintf(text, sizeof(text), "RX %lu rxf %lu", (unsigned long)dbgWifiRx[0].count, (unsigned long)dbgWifiRxQueueFull); break;
            case 3: DebugWifiEspNowRssi(text, sizeof(text), dbgWifiRx[0], now); break;
            case 4: if(dbgWifiRx[1].count) snprintf(text, sizeof(text), "PD %lu", (unsigned long)dbgWifiRx[1].count); break;
            case 5: if(dbgWifiRx[1].count) DebugWifiEspNowRssi(text, sizeof(text), dbgWifiRx[1], now); break;
            }
            // EN: Spaces up to the line's width clear the old text. / IT: Gli spazi fino alla larghezza della riga cancellano il testo vecchio.
            snprintf(want[i], sizeof(want[i]), "%-*.*s", lineW[i], lineW[i], text);
        }
        pending = true;
    }
    for(uint8_t i = 0; i < DBG_WIFI_LINES; ++i) {
        // EN: Only the characters that changed: the display sends only the area drawn. One line per call.
        // IT: Solo i caratteri cambiati: il display invia solo la zona disegnata. Una riga per chiamata.
        uint8_t first = 0, last = strlen(want[i]);
        if(shown[i][0]) {
            while(want[i][first] && want[i][first] == shown[i][first]) ++first;
            if(!want[i][first]) continue;        // unchanged / invariata
            while(want[i][last - 1] == shown[i][last - 1]) --last;
        }
        strcpy(shown[i], want[i]);
        char part[22];
        memcpy(part, &want[i][first], last - first);
        part[last - first] = 0;
        FW_Common::OLED.display->setTextSize(1);
        FW_Common::OLED.display->setTextColor(WHITE, BLACK);
        FW_Common::OLED.display->setCursor(lineX[i] + 6 * first, 16 + 8 * i);
        FW_Common::OLED.display->print(part);
        FW_Common::OLED.display->display();
        return;
    }
    pending = false;
    #undef DBG_WIFI_LINES
}
#endif // DEBUG_WIFI_ESPNOW
#if defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_WIRELESS_ENABLE) && defined(OPENFIRE_WIRELESS_DEVICE_ESPNOW) && defined(OPENFIRE_USE_ESPNOW_UNIFIED_PACKET)
// EN: Wireless, Run mode only. Every report (mouse, keyboard, gamepad) goes out as the unified packet with
//     the whole state, without any confirmation from the dongle. While the aim moves, a report goes out at
//     every camera frame, so a lost packet is replaced a few ms later. With the aim off the screen, or steady,
//     nothing else goes out: a lost release left the key held on the computer, which then repeats it. So,
//     after a change of keys, gamepad (buttons, D-pad, axes) or mouse buttons, when no report has gone out for
//     HID_REPEAT_FIRST_MS, the unified packet is sent again, up to HID_REPEAT_COUNT times, each
//     HID_REPEAT_GAP_MS after the last one, and only with the radio queue empty. The dongle passes a report
//     to the computer only when it differs from the last one, so a copy changes nothing there. The wireless
//     library is unchanged.
// IT: Wireless, solo in modalita' Run. Ogni report (mouse, tastiera, gamepad) parte come pacchetto unico con
//     lo stato intero, senza conferma dal dongle. Mentre la mira si muove, parte un report a ogni frame della
//     camera, quindi un pacchetto perso viene sostituito pochi ms dopo. Con la mira fuori dallo schermo, o
//     ferma, non parte altro: un rilascio perso lasciava il tasto premuto sul computer, che poi lo ripete.
//     Quindi, dopo un cambio di tasti, gamepad (pulsanti, D-pad, assi) o tasti del mouse, se da
//     HID_REPEAT_FIRST_MS non e' partito un report, il pacchetto unico viene rinviato, fino a HID_REPEAT_COUNT
//     volte, ognuna HID_REPEAT_GAP_MS dopo la precedente, e solo con la coda della radio vuota. Il dongle passa
//     un report al computer solo se e' diverso dall'ultimo, quindi li' una copia non cambia nulla. La libreria
//     wireless non cambia.
#define HID_REPEAT_FIRST_MS 12
#define HID_REPEAT_GAP_MS   40
#define HID_REPEAT_COUNT    5
static void WirelessHidRepeat(const bool fullTx)
{
    static uint8_t last[sizeof(Keyboard._keyReport) + sizeof(Gamepad16.gamepad16Report) + 1];
    static uint8_t repeats = HID_REPEAT_COUNT;   // nothing to repeat at start / niente da ripetere all'avvio
    static uint32_t lastFullMs = 0;              // last report or change / ultimo report o cambio

    if(!TinyUSBDevices.onBattery || TinyUSBDevices.wireless_mode != WIRELESS_MODE::ENABLE_ESP_NOW_TO_DONGLE)
        return;
    if(fullTx) lastFullMs = millis();            // EN: a report carried the whole state / IT: un report ha portato lo stato intero

    // EN: Keys, whole gamepad (axes too: a lost stick release), mouse buttons. / IT: Tasti, gamepad intero (anche gli assi: un ritorno dello stick perso), tasti del mouse.
    uint8_t state[sizeof(last)];
    memcpy(state, &Keyboard._keyReport, sizeof(Keyboard._keyReport));
    memcpy(&state[sizeof(Keyboard._keyReport)], &Gamepad16.gamepad16Report, sizeof(Gamepad16.gamepad16Report));
    state[sizeof(state) - 1] = AbsMouse5.absmouse5Report.buttons;

    if(memcmp(state, last, sizeof(last))) {
        // EN: The change goes out with its own report (fullTx above), and the copies follow the last report. Here
        //     the time is set only when no copies are due, for a change that went out without fullTx.
        // IT: Il cambio parte con il suo report (fullTx sopra), e le copie seguono l'ultimo report. Qui il tempo
        //     si fissa solo se non ci sono copie da inviare, per un cambio partito senza fullTx.
        memcpy(last, state, sizeof(last));
        if(repeats >= HID_REPEAT_COUNT) lastFullMs = millis();
        repeats = 0;
        return;
    }
    if(repeats >= HID_REPEAT_COUNT) return;

    // EN: A report still waiting goes out anyway with the whole state.
    // IT: Un report ancora in attesa parte comunque con lo stato intero.
    if(TinyUSBDevices.newReport[TinyUSBDevices_::reportMouse] || TinyUSBDevices.newReport[TinyUSBDevices_::reportKeyboard] ||
       TinyUSBDevices.newReport[TinyUSBDevices_::reportGamepad]) return;

    // EN: Radio busy (its queue not empty yet): the last copy may still be waiting there, a new one now would go
    //     out in the same frame. So wait until it is empty.
    // IT: Radio occupata (la sua coda non e' ancora vuota): l'ultima copia puo' essere ancora li', una nuova ora
    //     partirebbe nello stesso frame. Quindi si aspetta che sia vuota.
    if(SerialWireless.readIndex != SerialWireless.writeIndex) return;

    if(millis() - lastFullMs < (repeats ? HID_REPEAT_GAP_MS : HID_REPEAT_FIRST_MS)) return;

    report_all_MOUSE_KEY_PAD_TX_wifi_espnow();
    lastFullMs = millis();
    ++repeats;
}
#endif

#ifdef DUAL_CORE
// Second core setup
// does... nothing, since timing is kinda important.
void setup1()
{
    // i sleep
}

// Second core main loop
// currently handles all button & serial processing when Core 0 is in ExecRunMode()
void loop1()
{
    #ifdef ARDUINO_ARCH_ESP32
        esp32_fifo.pop();
    #else // rp2040
    rp2040.fifo.pop();
    #endif
    while(FW_Common::gunMode == FW_Const::GunMode_Run) {
        // EN: Pause input processing here while standby turns the radio off and restores it.
        // IT: Ferma qui gli input mentre lo standby spegne e ripristina la radio.
        OF_Standby::WaitIfPaused();

        // All buttons' outputs except for the trigger are processed here.
        FW_Common::buttons.Poll(0);

        #ifdef USES_TEMP
            if(OF_Prefs::pins[OF_Const::tempPin] > -1)
                OF_FFB::TemperatureUpdate();
        #endif // USES_TEMP

        // For processing the trigger specifically.
        // (FW_Common::buttons.debounced is a binary variable intended to be read 1 bit at a time,
        // with the 0'th point == rightmost == decimal 1 == trigger, 3 = start, 4 = select)
        if(bitRead(FW_Common::buttons.debounced, FW_Const::BtnIdx_Trigger))   // Check if we pressed the Trigger this run.
            TriggerFire();                                  // Handle button events and feedback ourselves.
        else TriggerNotFire();                              // Releasing button inputs and sending stop signals to feedback devices.

        if(millis() - lastUSBpoll >= POLL_RATE) {
            #ifdef USES_ANALOG
                if(FW_Common::analogIsValid) AnalogStickPoll();
            #endif // USES_ANALOG
            lastUSBpoll = millis();
            #if defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_WIRELESS_ENABLE) && defined(OPENFIRE_WIRELESS_DEVICE_ESPNOW) && defined(OPENFIRE_USE_ESPNOW_UNIFIED_PACKET)
                const bool hidFullTx = TinyUSBDevices.newReport[TinyUSBDevices_::reportMouse] || TinyUSBDevices.newReport[TinyUSBDevices_::reportKeyboard] ||
                                       TinyUSBDevices.newReport[TinyUSBDevices_::reportGamepad];   // EN: every report goes out as the whole state / IT: ogni report parte come stato intero
            #endif
            FW_Common::buttons.SendReports();
            #if defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_WIRELESS_ENABLE) && defined(OPENFIRE_WIRELESS_DEVICE_ESPNOW) && defined(OPENFIRE_USE_ESPNOW_UNIFIED_PACKET)
                WirelessHidRepeat(hidFullTx);   // EN/IT: see above / vedi sopra
            #endif
        }

        if(Serial.available()) OF_Serial::SerialProcessing();

        // Web configuration mode: an App can also dock through the WebSocket.
        if(OF_WebConfigModeActive && OF_Serial::AppSerialWebDockPending())
            OF_Serial::SerialProcessingWebDock();

        if(FW_Common::gunMode != FW_Const::GunMode_Run)
            break;

        #ifdef MAMEHOOKER
            if(OF_Serial::serialMode) OF_Serial::SerialHandling();                                   // Process the force feedback from the current queue.
        #endif // MAMEHOOKER
        
        if(FW_Common::buttons.pressedReleased == FW_Const::EscapeKeyBtnMask)
            SendEscapeKey();

        if(OF_Prefs::toggles[OF_Const::holdToPause]) {
            if(FW_Common::buttons.debounced == FW_Const::EnterPauseModeHoldBtnMask
               && !FW_Common::lastSeen && !pauseHoldStarted) {
                pauseHoldStarted = true;
                pauseHoldStartstamp = millis();
                if(!OF_Serial::serialMode)
                    Serial.println("Started holding pause mode signal buttons!");

            } else if(pauseHoldStarted && (FW_Common::buttons.debounced != FW_Const::EnterPauseModeHoldBtnMask || FW_Common::lastSeen)) {
                pauseHoldStarted = false;
                if(!OF_Serial::serialMode)
                    Serial.println("Either stopped holding pause mode buttons, aimed onscreen, or pressed other buttons");

            } else if(pauseHoldStarted) {
                unsigned long t = millis();
                if(t - pauseHoldStartstamp > OF_Prefs::settings[OF_Const::holdToPauseLength]) {
                    // in the infinitely tiny chance that this happens at the same time as a serial-pinged Dock request:
                    if(FW_Common::gunMode == FW_Const::GunMode_Run) {
                        // Signal the main core to set mode, since it's more stable there.
                        // Pop blocks until we get the okay from the main core (the value returned doesn't matter atm)
                        #ifdef ARDUINO_ARCH_ESP32
                            esp32_fifo.push(FW_Const::GunMode_Pause);
                            esp32_fifo.pop();
                        #else // rp2040 
                        rp2040.fifo.push(FW_Const::GunMode_Pause);
                        rp2040.fifo.pop();
                        #endif
                    }
                }
            }
        } else {
            if(FW_Common::buttons.pressedReleased == FW_Const::EnterPauseModeBtnMask ||
               FW_Common::buttons.pressedReleased == FW_Const::BtnMask_Home) {
                // in the infinitely tiny chance that this happens at the same time as a serial-pinged Dock request:
                if(FW_Common::gunMode == FW_Const::GunMode_Run) {
                    // Signal the main core to set mode, since it's more stable there.
                    // Pop blocks until we get the okay from the main core (the value returned doesn't matter atm)
                    #ifdef ARDUINO_ARCH_ESP32
                        esp32_fifo.push(FW_Const::GunMode_Pause);
                        esp32_fifo.pop();
                    #else // rp2040                    
                    rp2040.fifo.push(FW_Const::GunMode_Pause);
                    rp2040.fifo.pop();
                    #endif
                }
            }
        }
        
        #if defined(ARDUINO_ARCH_ESP32) && defined(DUAL_CORE)
        // Block this task for 1 millisecond (or 1 tick). 
        // This allows the Idle Task (priority 0) to run,
        // reset the Watchdog, and clean up the system.
        // /
        // Blocca questo task per 1 millisecondo (o 1 tick).
        // Questo permette all'Idle Task (priorità 0) di girare, 
        // nutrire il Watchdog e pulire il sistema.
        vTaskDelay(pdMS_TO_TICKS(1));
        //yield();
        #endif // defined(ARDUINO_ARCH_ESP32) && defined(DUAL_CORE)
        
    }
}
#endif // DUAL_CORE
// #endif // ARDUINO_ARCH_RP2040 // [ESP32_PORT] removed and placed on top / tolto messo sopra

// Main core events hub
// splits off into subsequent ExecModes depending on circumstances
void loop()
{
    // poll/update button states with 1ms interval so debounce mask is more effective
    FW_Common::buttons.Poll(1);
    FW_Common::buttons.Repeat();

    if(OF_Prefs::toggles[OF_Const::holdToPause] && pauseHoldStarted) {
        #ifdef USES_RUMBLE
            if(OF_Prefs::toggles[OF_Const::rumble]) {
                analogWrite(OF_Prefs::pins[OF_Const::rumblePin], OF_Prefs::settings[OF_Const::rumbleStrength]);
                delay(300);
                #ifdef ARDUINO_ARCH_ESP32
                    analogWrite(OF_Prefs::pins[OF_Const::rumblePin], 0); // [ESP32_PORT] per ESP32
                #else //rp2040
                digitalWrite(OF_Prefs::pins[OF_Const::rumblePin], LOW);
                #endif
            }
        #endif // USES_RUMBLE

        // if any buttons are still held, keep polling until all buttons are debounced
        while(FW_Common::buttons.debounced)
            FW_Common::buttons.Poll(1);

        pauseHoldStarted = false;
        pauseModeSelectingProfile = false;
        pauseModeSelectingOutput = false;
    }

    #ifdef MAMEHOOKER
        if(Serial.available()) OF_Serial::SerialProcessing();
    #endif // MAMEHOOKER

    // Web configuration mode: an App can also dock through the WebSocket.
    // Run mode is served by ExecRunMode()/loop1(); polling here only in Pause
    // avoids signalling the second core from the main core.
    if(OF_WebConfigModeActive && FW_Common::gunMode == FW_Const::GunMode_Pause &&
       OF_Serial::AppSerialWebDockPending())
        OF_Serial::SerialProcessingWebDock();

    switch(FW_Common::gunMode) {
        case FW_Const::GunMode_Pause:
            if(OF_Prefs::toggles[OF_Const::simplePause]) {
                if(pauseModeSelectingOutput) {
                    if(FW_Common::buttons.pressedReleased == FW_Const::BtnMask_A ||
                       FW_Common::buttons.pressedReleased == FW_Const::BtnMask_Up) {
                        SetOutputModeSelection(false);
                    } else if(FW_Common::buttons.pressedReleased == FW_Const::BtnMask_B ||
                              FW_Common::buttons.pressedReleased == FW_Const::BtnMask_Down) {
                        SetOutputModeSelection(true);
                    } else if(FW_Common::buttons.pressedReleased == FW_Const::BtnMask_Trigger) {
                        OutputModeChange(outputModeSelection);
                        pauseModeSelectingOutput = false;
                        FW_Common::pauseModeSelection = FW_Const::PauseMode_OutputMode;

                        if(!OF_Serial::serialMode)
                            Serial.println("Going back to the main menu...");

                        #ifdef LED_ENABLE
                            OF_RGB::LedUpdate(0,100,200);
                        #endif // LED_ENABLE

                        #ifdef USES_DISPLAY
                            FW_Common::OLED.PauseListUpdate(ExtDisplay::ScreenPause_OutputMode);
                        #endif // USES_DISPLAY

                    } else if(FW_Common::buttons.pressedReleased & FW_Const::ExitPauseModeBtnMask) {
                        if(!OF_Serial::serialMode)
                            Serial.println("Exiting output mode selection.");

                        pauseModeSelectingOutput = false;

                        #ifdef LED_ENABLE
                            for(uint i = 0; i < 2; ++i) {
                                OF_RGB::LedUpdate(180,180,180);
                                delay(125);
                                OF_RGB::LedOff();
                                delay(100);
                            }
                            OF_RGB::LedUpdate(0,100,200);
                        #endif // LED_ENABLE

                        FW_Common::pauseModeSelection = FW_Const::PauseMode_OutputMode;

                        #ifdef USES_DISPLAY
                            FW_Common::OLED.PauseListUpdate(ExtDisplay::ScreenPause_OutputMode);
                        #endif // USES_DISPLAY
                    }
                } else if(pauseModeSelectingProfile) {
                    //if(FW_Common::buttons.pressedReleased == FW_Const::BtnMask_A) {
                    if(FW_Common::buttons.pressedReleased == FW_Const::BtnMask_A ||
                       FW_Common::buttons.pressedReleased == FW_Const::BtnMask_Up) {
                        SetProfileSelection(false);
                    //} else if(FW_Common::buttons.pressedReleased == FW_Const::BtnMask_B) {
                    } else if(FW_Common::buttons.pressedReleased == FW_Const::BtnMask_B||
                              FW_Common::buttons.pressedReleased == FW_Const::BtnMask_Down) {
                        SetProfileSelection(true);
                    } else if(FW_Common::buttons.pressedReleased == FW_Const::BtnMask_Trigger) {
                        FW_Common::SelectCalProfile(profileModeSelection);
                        pauseModeSelectingProfile = false;
                        FW_Common::pauseModeSelection = FW_Const::PauseMode_Calibrate;

                        if(!OF_Serial::serialMode) {
                            Serial.print("Switched to profile: ");
                            Serial.println(OF_Prefs::profiles[OF_Prefs::currentProfile].name);
                            Serial.println("Going back to the main menu...");
                            Serial.println("Selecting: Calibrate current profile");
                        }

                        #ifdef USES_DISPLAY
                            FW_Common::OLED.PauseListUpdate(ExtDisplay::ScreenPause_Calibrate);
                        #endif // USES_DISPLAY

                    } else if(FW_Common::buttons.pressedReleased & FW_Const::ExitPauseModeBtnMask) {
                        if(!OF_Serial::serialMode)
                            Serial.println("Exiting profile selection.");

                        pauseModeSelectingProfile = false;

                        #ifdef LED_ENABLE
                            for(uint i = 0; i < 2; ++i) {
                                OF_RGB::LedUpdate(180,180,180);
                                delay(125);
                                OF_RGB::LedOff();
                                delay(100);
                            }
                            OF_RGB::LedUpdate(255,0,0);
                        #endif // LED_ENABLE

                        FW_Common::pauseModeSelection = FW_Const::PauseMode_Calibrate;

                        #ifdef USES_DISPLAY
                            FW_Common::OLED.PauseListUpdate(ExtDisplay::ScreenPause_Calibrate);
                        #endif // USES_DISPLAY
                    }
                //} else if(FW_Common::buttons.pressedReleased == FW_Const::BtnMask_A) {
                } else if(FW_Common::buttons.pressedReleased == FW_Const::BtnMask_A ||
                            FW_Common::buttons.pressedReleased == FW_Const::BtnMask_Up) {
                    SetPauseModeSelection(false);
                //} else if(FW_Common::buttons.pressedReleased == FW_Const::BtnMask_B) {
                } else if(FW_Common::buttons.pressedReleased == FW_Const::BtnMask_B ||
                            FW_Common::buttons.pressedReleased == FW_Const::BtnMask_Down) {
                    SetPauseModeSelection(true);
                } else if(FW_Common::buttons.pressedReleased == FW_Const::BtnMask_Trigger) {
                    switch(FW_Common::pauseModeSelection) {
                        case FW_Const::PauseMode_Calibrate:
                          FW_Common::SetMode(FW_Const::GunMode_Calibration);
                          if(!OF_Serial::serialMode) {
                              Serial.print("Calibrating for current profile: ");
                              Serial.println(OF_Prefs::profiles[OF_Prefs::currentProfile].name);
                          }
                          break;
                        case FW_Const::PauseMode_ProfileSelect:
                          if(!OF_Serial::serialMode) {
                              Serial.println("Pick a profile!");
                              Serial.print("Current profile in use: ");
                              Serial.println(OF_Prefs::profiles[OF_Prefs::currentProfile].name);
                          }
                          pauseModeSelectingProfile = true;
                          profileModeSelection = OF_Prefs::currentProfile;
                          #ifdef USES_DISPLAY
                              FW_Common::OLED.PauseProfileUpdate(profileModeSelection, OF_Prefs::profiles[0].name, OF_Prefs::profiles[1].name, OF_Prefs::profiles[2].name, OF_Prefs::profiles[3].name);
                          #endif // USES_DISPLAY
                          #ifdef LED_ENABLE
                              OF_RGB::SetLedPackedColor(OF_Prefs::profiles[OF_Prefs::currentProfile].color);
                          #endif // LED_ENABLE
                          break;
                        case FW_Const::PauseMode_OutputMode:
                          outputModeSelection = FW_Common::GetOutputMode();
                          if(!OF_Serial::serialMode) {
                              Serial.println("Pick an output mode!");
                              Serial.print("Current output mode: ");
                              Serial.println(FW_Const::OutputModeLabels[outputModeSelection]);
                          }
                          pauseModeSelectingOutput = true;
                          #ifdef USES_DISPLAY
                              FW_Common::OLED.PauseOutputModeUpdate(outputModeSelection, outputModeSelection);
                          #endif // USES_DISPLAY
                          #ifdef LED_ENABLE
                              OutputModeLed(outputModeSelection);
                          #endif // LED_ENABLE
                          break;
                        case FW_Const::PauseMode_Save:
                          if(!OF_Serial::serialMode)
                              Serial.println("Saving...");
                          FW_Common::SavePreferences();
                          break;
                        #ifdef USES_RUMBLE
                        case FW_Const::PauseMode_RumbleToggle:
                          if(!OF_Serial::serialMode)
                              Serial.println("Toggling rumble!");
                          RumbleToggle();
                          break;
                        #endif // USES_RUMBLE
                        #ifdef USES_SOLENOID
                        case FW_Const::PauseMode_SolenoidToggle:
                          if(!OF_Serial::serialMode)
                              Serial.println("Toggling solenoid!");
                          SolenoidToggle();
                          break;
                        #endif // USES_SOLENOID
                        /*
                        #ifdef USES_SOLENOID
                        case FW_Const::PauseMode_BurstFireToggle:
                          Serial.println("Toggling solenoid burst firing!");
                          BurstFireToggle();
                          break;
                        #endif // USES_SOLENOID
                        */
                        case FW_Const::PauseMode_EscapeSignal:
                          SendEscapeKey();

                          #ifdef USES_DISPLAY
                              FW_Common::OLED.TopPanelUpdate("Sent Escape Key!");
                          #endif // USES_DISPLAY

                          #ifdef LED_ENABLE
                              for(uint i = 0; i < 3; ++i) {
                                  OF_RGB::LedUpdate(150,0,150);
                                  delay(55);
                                  OF_RGB::LedOff();
                                  delay(40);
                              }
                          #endif // LED_ENABLE

                          #ifdef USES_DISPLAY
                              FW_Common::OLED.TopPanelUpdate("Using ", OF_Prefs::profiles[OF_Prefs::currentProfile].name);
                          #endif // USES_DISPLAY
                          break;
                        /*case FW_Const::PauseMode_Exit:
                          Serial.println("Exiting pause mode...");
                          if(FW_Common::runMode == FW_Const::RunMode_Processing) {
                              switch(OF_Prefs::profiles[OF_Prefs::currentProfile].FW_Common::runMode) {
                                  case FW_Const::RunMode_Normal:
                                    FW_Common::SetFW_Const::RunMode(FW_Const::RunMode_Normal);
                                    break;
                                  case FW_Const::RunMode_Average:
                                    FW_Common::SetFW_Const::RunMode(FW_Const::RunMode_Average);
                                    break;
                                  case FW_Const::RunMode_Average2:
                                    FW_Common::SetFW_Const::RunMode(FW_Const::RunMode_Average2);
                                    break;
                                  default:
                                    break;
                              }
                          }
                          FW_Common::SetMode(FW_Const::GunMode_Run);
                          break;
                        */
                        default:
                          Serial.println("Oops, somethnig went wrong.");
                          break;
                    }
                } else if(FW_Common::buttons.pressedReleased & FW_Const::ExitPauseModeBtnMask) {
                    if(!OF_Serial::serialMode)
                        Serial.println("Exiting pause mode...");
                    FW_Common::SetMode(FW_Const::GunMode_Run);
                }

                if(pauseExitHoldStarted && FW_Common::buttons.debounced & FW_Const::ExitPauseModeHoldBtnMask) {
                    unsigned long t = millis();
                    if(t - pauseHoldStartstamp > (OF_Prefs::settings[OF_Const::holdToPauseLength] / 2)) {
                        if(!OF_Serial::serialMode)
                            Serial.println("Exiting pause mode via hold...");

                        if(FW_Common::runMode == FW_Const::RunMode_Processing) {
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
                                default:
                                  break;
                            }
                        }

                        #ifdef USES_RUMBLE
                            if(OF_Prefs::toggles[OF_Const::rumble]) for(uint i = 0; i < 3; ++i) {
                                analogWrite(OF_Prefs::pins[OF_Const::rumblePin], OF_Prefs::settings[OF_Const::rumbleStrength]);
                                delay(80);
                                #ifdef ARDUINO_ARCH_ESP32
                                    analogWrite(OF_Prefs::pins[OF_Const::rumblePin], 0);  // [ESP32_PORT] per ESP32
                                #else // rp2040
                                digitalWrite(OF_Prefs::pins[OF_Const::rumblePin], LOW);
                                #endif
                                delay(50);
                            }
                        #endif // USES_RUMBLE

                        // if any buttons are still held, keep polling until all buttons are debounced
                        while(FW_Common::buttons.debounced)
                            FW_Common::buttons.Poll(1);

                        pauseModeSelectingProfile = false;
                        pauseModeSelectingOutput = false;
                        FW_Common::SetMode(FW_Const::GunMode_Run);
                        pauseExitHoldStarted = false;
                    }
                } else if(FW_Common::buttons.debounced & FW_Const::ExitPauseModeHoldBtnMask) {
                    pauseExitHoldStarted = true;
                    pauseHoldStartstamp = millis();
                } else if(FW_Common::buttons.pressedReleased & FW_Const::ExitPauseModeHoldBtnMask)
                    pauseExitHoldStarted = false;

            } else if(FW_Common::buttons.pressedReleased & FW_Const::ExitPauseModeBtnMask) {
                FW_Common::SetMode(FW_Const::GunMode_Run);
            } else if(FW_Common::buttons.pressedReleased == FW_Const::BtnMask_Trigger) {
                FW_Common::SetMode(FW_Const::GunMode_Calibration);
            } else if(FW_Common::buttons.pressedReleased == FW_Const::RunModeNormalBtnMask) {
                FW_Common::SetRunMode(FW_Const::RunMode_Normal);
            } else if(FW_Common::buttons.pressedReleased == FW_Const::RunModeAverageBtnMask) {
                FW_Common::SetRunMode(FW_Common::runMode == FW_Const::RunMode_Average ? FW_Const::RunMode_Average2 : FW_Const::RunMode_Average);
            } else if(FW_Common::buttons.pressedReleased == FW_Const::IRSensitivityUpBtnMask) {
                IncreaseIrSensitivity(OF_Prefs::profiles[OF_Prefs::currentProfile].irSens);
            } else if(FW_Common::buttons.pressedReleased == FW_Const::IRSensitivityDownBtnMask) {
                DecreaseIrSensitivity(OF_Prefs::profiles[OF_Prefs::currentProfile].irSens);
            } else if(FW_Common::buttons.pressedReleased == FW_Const::SaveBtnMask) {
                FW_Common::SavePreferences();
            } else if(FW_Common::buttons.pressedReleased == FW_Const::OutputModeNextBtnMask) {
                OutputModeChange((uint8_t)((FW_Common::GetOutputMode() + 1) % FW_Const::OutputModeCount));
            } else if(FW_Common::buttons.pressedReleased == FW_Const::OutputModePrevBtnMask) {
                OutputModeChange((uint8_t)((FW_Common::GetOutputMode() + FW_Const::OutputModeCount - 1) % FW_Const::OutputModeCount));
            #ifdef USES_RUMBLE
                // Software toggle only without a hardware switch (the switch would override it in
                // run mode) and with a rumble pin, as in the Simple Pause Menu.
                } else if(FW_Common::buttons.pressedReleased == FW_Const::RumbleToggleBtnMask &&
                          OF_Prefs::pins[OF_Const::rumbleSwitch] < 0 && OF_Prefs::pins[OF_Const::rumblePin] >= 0) {
                    RumbleToggle();
            #endif // USES_RUMBLE
            #ifdef USES_SOLENOID
                // Software toggle only without a hardware switch (the switch would override it in
                // run mode) and with a solenoid pin, as in the Simple Pause Menu.
                } else if(FW_Common::buttons.pressedReleased == FW_Const::SolenoidToggleBtnMask &&
                          OF_Prefs::pins[OF_Const::solenoidSwitch] < 0 && OF_Prefs::pins[OF_Const::solenoidPin] >= 0) {
                    SolenoidToggle();
            #endif // USES_SOLENOID
            } else SelectCalProfileFromBtnMask(FW_Common::buttons.pressedReleased);

            if(!OF_Serial::serialMode)
                OF_Serial::PrintResults();
            
            break;
        case FW_Const::GunMode_Docked:
            ExecGunModeDocked();
            break;
        case FW_Const::GunMode_Calibration:
            FW_Common::ExecCalMode();
            break;
        default:
            /* ---------------------- LET'S GO --------------------------- */
            switch(FW_Common::runMode) {
            case FW_Const::RunMode_Processing:
                //ExecRunModeProcessing();
                //break;
            case FW_Const::RunMode_Average:
            case FW_Const::RunMode_Average2:
            case FW_Const::RunMode_Normal:
            default:
                ExecRunMode();
                break;
            }
            break;
    }

#ifdef DEBUG_SERIAL
    OF_Serial::PrintDebugSerial();
#endif // DEBUG_SERIAL
}

/*        -----------------------------------------------        */
/* --------------------------- METHODS ------------------------- */
/*        -----------------------------------------------        */

// Set while the PC has the trigger pressed. Kept apart from OF_FFB::triggerHeld, which FFBShutdown() clears.
bool triggerHidPressed = false;

// Main core loop
void ExecRunMode()
{
#ifdef DEBUG_SERIAL
    Serial.print("exec run mode ");
    Serial.println(FW_Const::RunModeLabels[FW_Common::runMode]);
#endif

    #if defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_WIRELESS_ENABLE)
    // EN: A timer request can remain pending while Run is inactive (menu/calibration).
    // A new radio transmission updates the timeout but does not cancel that request: discard it on entry.
    // IT: Una richiesta del timer puo' restare pendente fuori dal Run (menu/calibrazione).
    // Un nuovo invio radio aggiorna il tempo ma non annulla quella richiesta: la scartiamo all'ingresso.
    lastRadioTxMs = millis();
    OF_Standby::standbyRequested = false;
    #endif

    FW_Common::buttons.ReportEnable();
    triggerHidPressed = false;                              // Leaving Run released all the buttons.
    FW_Common::triggerPressedOffscreen = false;
    if(FW_Common::justBooted) {
        // center the joystick so RetroArch doesn't throw a hissy fit about uncentered joysticks
        delay(100);  // Exact time needed to wait seems to vary, so make a safe assumption here.
        Gamepad16.releaseAll();
        FW_Common::justBooted = false;
    }

    #if /*defined(ARDUINO_ARCH_RP2040) &&*/ defined(DUAL_CORE)
        // wake up second core
        #ifdef ARDUINO_ARCH_ESP32
            esp32_fifo.push(0);
        #else // rp2040
        rp2040.fifo.push(0);
        #endif
    #endif // ARDUINO_ARCH_RP2040 && DUAL_CORE

    for(;;) {
        // Setting the state of our toggles, if used.
        // Only sets these values if the switches are mapped to valid pins.
        #ifdef USES_SWITCHES
            #ifdef USES_RUMBLE
                if(OF_Prefs::pins[OF_Const::rumbleSwitch] >= 0) {
                    OF_Prefs::toggles[OF_Const::rumble] = !(digitalRead(OF_Prefs::pins[OF_Const::rumbleSwitch]) ^ ((LightgunButtons::invertMask >> OF_Const::rumbleSwitch) & 1));
                    #ifdef MAMEHOOKER
                    if(!OF_Serial::serialMode) {
                    #endif // MAMEHOOKER
                        if(!OF_Prefs::toggles[OF_Const::rumble] && OF_FFB::rumbleHappening)
                            OF_FFB::FFBShutdown();
                    #ifdef MAMEHOOKER
                    }
                    #endif // MAMEHOOKER
                }
            #endif // USES_RUMBLE
            #ifdef USES_SOLENOID
                if(OF_Prefs::pins[OF_Const::solenoidSwitch] >= 0) {
                    OF_Prefs::toggles[OF_Const::solenoid] = !(digitalRead(OF_Prefs::pins[OF_Const::solenoidSwitch]) ^ ((LightgunButtons::invertMask >> OF_Const::solenoidSwitch) & 1));
                    #ifdef MAMEHOOKER
                    if(!OF_Serial::serialMode) {
                    #endif // MAMEHOOKER
                        if(!OF_Prefs::toggles[OF_Const::solenoid] && (OF_FFB::GetSolenoid() || OF_FFB::burstFiring)) {  // also ends a burst between two shots
                            OF_FFB::FFBShutdown();
                        }
                    #ifdef MAMEHOOKER
                    }
                    #endif // MAMEHOOKER
                }
            #endif // USES_SOLENOID
            if(OF_Prefs::pins[OF_Const::autofireSwitch] >= 0)
                OF_Prefs::toggles[OF_Const::autofire] = !(digitalRead(OF_Prefs::pins[OF_Const::autofireSwitch]) ^ ((LightgunButtons::invertMask >> OF_Const::autofireSwitch) & 1));
        #endif // USES_SWITCHES

        if(FW_Common::irPosUpdateTick) {
            FW_Common::irPosUpdateTick = 0;
            FW_Common::GetPosition();
            if(OF_Standby::standbyRequested) OF_Standby::Check();
        }
        #ifdef USES_DISPLAY
            else {
                FW_Common::OLED.IdleOps();
                #if defined(DEBUG_WIFI_ESPNOW) && defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_WIRELESS_ENABLE) && defined(OPENFIRE_WIRELESS_DEVICE_ESPNOW) && defined(USES_DISPLAY)
                    DebugWifiEspNowDisplay();   // EN/IT: see its definition / vedi la sua definizione
                #endif // DEBUG_WIFI_ESPNOW
                #ifdef MAMEHOOKER
                    // Solenoid feedback on the second core is hella wonky when ammo updates are performed there likely due to blocking I2C transactions,
                    // so just do it here using the signal sent by it.
                    if(OF_Serial::serialDisplayChange) {
                        if(FW_Common::OLED.serialDisplayType == ExtDisplay::ScreenSerial_Ammo) {
                            FW_Common::OLED.PrintAmmo(OF_Serial::serialAmmoCount);
                        } else if(FW_Common::OLED.serialDisplayType == ExtDisplay::ScreenSerial_Life && FW_Common::OLED.lifeBar) {
                            FW_Common::OLED.PrintLife(FW_Common::dispLifePercentage);
                        } else if(FW_Common::OLED.serialDisplayType == ExtDisplay::ScreenSerial_Life) {
                            FW_Common::OLED.PrintLife(OF_Serial::serialLifeCount);
                        } else if(FW_Common::OLED.serialDisplayType == ExtDisplay::ScreenSerial_Both && FW_Common::OLED.lifeBar) {
                            FW_Common::OLED.PrintAmmo(OF_Serial::serialAmmoCount);
                            FW_Common::OLED.PrintLife(FW_Common::dispLifePercentage);
                        } else if(FW_Common::OLED.serialDisplayType == ExtDisplay::ScreenSerial_Both) {
                            FW_Common::OLED.PrintAmmo(OF_Serial::serialAmmoCount);
                            FW_Common::OLED.PrintLife(OF_Serial::serialLifeCount);
                        }

                        OF_Serial::serialDisplayChange = false;
                    }
                #endif // MAMEHOOKER
            }
        #endif // USES_DISPLAY

        // If using RP2040, we offload the button processing to the second core.
        #if /*!defined(ARDUINO_ARCH_RP2040) ||*/ !defined(DUAL_CORE)  // [ESP32_PORT] per ESP32     

        #ifdef USES_TEMP
            if(OF_Prefs::pins[OF_Const::tempPin] > -1)
                OF_FFB::TemperatureUpdate();
        #endif // USES_TEMP

        FW_Common::buttons.Poll(0);

        // For processing the trigger specifically.
        // (FW_Common::buttons.debounced is a binary variable intended to be read 1 bit at a time,
        // with the 0'th point == rightmost == decimal 1 == trigger, 3 = start, 4 = select)
        if(bitRead(FW_Common::buttons.debounced, FW_Const::BtnIdx_Trigger))   // Check if we pressed the Trigger this run.
            TriggerFire();                                  // Handle button events and feedback ourselves.
        else TriggerNotFire();                              // Releasing button inputs and sending stop signals to feedback devices.

        if(millis() - lastUSBpoll >= POLL_RATE) {
            #ifdef USES_ANALOG
                if(FW_Common::analogIsValid) AnalogStickPoll();
            #endif // USES_ANALOG
            lastUSBpoll = millis();
            #if defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_WIRELESS_ENABLE) && defined(OPENFIRE_WIRELESS_DEVICE_ESPNOW) && defined(OPENFIRE_USE_ESPNOW_UNIFIED_PACKET)
                const bool hidFullTx = TinyUSBDevices.newReport[TinyUSBDevices_::reportMouse] || TinyUSBDevices.newReport[TinyUSBDevices_::reportKeyboard] ||
                                       TinyUSBDevices.newReport[TinyUSBDevices_::reportGamepad];   // EN: every report goes out as the whole state / IT: ogni report parte come stato intero
            #endif
            FW_Common::buttons.SendReports();
            #if defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_WIRELESS_ENABLE) && defined(OPENFIRE_WIRELESS_DEVICE_ESPNOW) && defined(OPENFIRE_USE_ESPNOW_UNIFIED_PACKET)
                WirelessHidRepeat(hidFullTx);   // EN/IT: see above / vedi sopra
            #endif
        }

        // Run through serial receive buffer once this run, if it has contents.
        if(Serial.available()) OF_Serial::SerialProcessing();

        // Web configuration mode: an App can also dock through the WebSocket.
        if(OF_WebConfigModeActive && OF_Serial::AppSerialWebDockPending())
            OF_Serial::SerialProcessingWebDock();

        if(FW_Common::gunMode != FW_Const::GunMode_Run)
            return;

        #ifdef MAMEHOOKER
            if(OF_Serial::serialMode) OF_Serial::SerialHandling();                                   // Process the force feedback from the current queue.
        #endif // MAMEHOOKER

        if(FW_Common::buttons.pressedReleased == FW_Const::EscapeKeyBtnMask)
            SendEscapeKey();

        if(OF_Prefs::toggles[OF_Const::holdToPause]) {
            if((FW_Common::buttons.debounced == FW_Const::EnterPauseModeHoldBtnMask)
                && !FW_Common::lastSeen && !pauseHoldStarted) {
                pauseHoldStarted = true;
                pauseHoldStartstamp = millis();
                if(!OF_Serial::serialMode)
                    Serial.println("Started holding pause mode signal buttons!");

            } else if(pauseHoldStarted && (FW_Common::buttons.debounced != FW_Const::EnterPauseModeHoldBtnMask || FW_Common::lastSeen)) {
                pauseHoldStarted = false;
                if(!OF_Serial::serialMode)
                    Serial.println("Either stopped holding pause mode buttons, aimed onscreen, or pressed other buttons");

            } else if(pauseHoldStarted) {
                unsigned long t = millis();
                if(t - pauseHoldStartstamp > OF_Prefs::settings[OF_Const::holdToPauseLength]) {
                    // MAKE SURE EVERYTHING IS DISENGAGED:
                    OF_FFB::FFBShutdown();
                    FW_Common::SetMode(FW_Const::GunMode_Pause);
                    return;
                }
            }
        } else {
            if(FW_Common::buttons.pressedReleased == FW_Const::EnterPauseModeBtnMask || FW_Common::buttons.pressedReleased == FW_Const::BtnMask_Home) {
                // MAKE SURE EVERYTHING IS DISENGAGED:
                OF_FFB::FFBShutdown();
                FW_Common::SetMode(FW_Const::GunMode_Pause);
                return;
            }
        }
        #else  // if we're using dual cores, check the fifo.
        #ifdef ARDUINO_ARCH_ESP32
        if(esp32_fifo.pop_nb(&fifoData)) {
        #else // rp2040
        if(rp2040.fifo.pop_nb(&fifoData)) {
        #endif
            FW_Common::SetMode((FW_Const::GunMode_e)fifoData);
            fifoData = 0;
            // the value doesn't matter; all core1 is doing is waiting for any signal from the FIFO.
            #ifdef ARDUINO_ARCH_ESP32
                esp32_fifo.push(true);
            #else // rp2040
            rp2040.fifo.push(true);
            #endif
            return;
        }
        #endif // ARDUINO_ARCH_RP2040 || DUAL_CORE

#ifdef DEBUG_SERIAL
        ++frameCount;
        OF_Serial::PrintDebugSerial();
#endif // DEBUG_SERIAL
    }
}

// EN: Buttons to the App (Gun Tests, aim test): sBtnPressed / sBtnReleased at every change.
//     Over the wireless (dongle) link a lost event is not sent again, and a lost release left the button red
//     in Gun Tests until it was pressed again. So, on the wireless link, every release is repeated
//     100 and 300 ms later; a new press of that button stops its repeats. Both Apps only clear the
//     button on a release (the aim test ignores it), so a repeated release changes nothing.
//     A repeat is never sent while the button is held.
// IT: Tasti alla App (Gun Tests, prova puntamento): sBtnPressed / sBtnReleased a ogni cambio.
//     Sul collegamento wireless (dongle) un evento perso non viene rinviato, e un rilascio perso lasciava il
//     tasto rosso in Gun Tests fino alla pressione successiva. Quindi, sul collegamento wireless, ogni
//     rilascio viene ripetuto dopo 100 e 300 ms; una nuova pressione di quel tasto ferma le sue ripetizioni.
//     Entrambe le App al rilascio spengono solo il tasto (la prova puntamento lo ignora), quindi un
//     rilascio ripetuto non cambia nulla. Un rilascio ripetuto non viene mai inviato mentre il tasto è premuto.
static void AppSendButtonEvents()
{
    static uint32_t repeatMask = 0;
    static uint8_t repeatCount[ButtonCount];
    static unsigned long repeatFrom[ButtonCount];

    if(!(FW_Common::buttons.pressed | FW_Common::buttons.released | repeatMask))
        return;   // EN/IT: nothing to send (almost every call) / niente da inviare (quasi ogni chiamata)

    for(uint8_t i = 0; i < ButtonCount; ++i) {
        if(bitRead(FW_Common::buttons.pressed, i)) {
            bitClear(repeatMask, i);
            OF_Serial::AppSerialSendEvent(OF_Const::sBtnPressed, &i, 1);
        }
        if(bitRead(FW_Common::buttons.released, i)) {
            OF_Serial::AppSerialSendEvent(OF_Const::sBtnReleased, &i, 1);
            if(TinyUSBDevices.onBattery && !WebAppSerial::IsWebSocket()) {   // EN: not on the Wi-Fi WebSocket (TCP, reliable) / IT: non sul WebSocket Wi-Fi (TCP, affidabile)
                bitSet(repeatMask, i);
                repeatCount[i] = 0;
                repeatFrom[i] = millis();
            }
        }
    }

    if(repeatMask) {
        const unsigned long now = millis();
        for(uint8_t i = 0; i < ButtonCount; ++i)
            if(bitRead(repeatMask, i) && now - repeatFrom[i] >= (repeatCount[i] ? 300UL : 100UL)) {
                if(!bitRead(FW_Common::buttons.debounced, i))   // EN: never for a held button / IT: mai per un tasto premuto
                    OF_Serial::AppSerialSendEvent(OF_Const::sBtnReleased, &i, 1);
                if(++repeatCount[i] >= 2)
                    bitClear(repeatMask, i);
            }
    }
}

// from Samco_4IR_Test_BETA sketch
// for use with the Samco_4IR_Processing_Sketch_BETA Processing sketch
void ExecRunModeProcessing()
{
    FW_Common::buttons.ReportDisable();

    #ifdef USES_DISPLAY
        FW_Common::OLED.ScreenModeChange(ExtDisplay::Screen_IRTest);
    #endif // USES_DISPLAY

    for(;;) {
        FW_Common::buttons.Poll(1);

        // EN: Buttons to the App as in the docked loop (Gun Tests, aim test); the IR tester ignores them.
        // IT: Tasti alla App come nel ciclo docked (Gun Tests, prova puntamento); il tester IR li ignora.
        AppSendButtonEvents();

        const bool sessionInput = WebAppSerial::available() > 0;
        if(sessionInput || OF_Serial::AppSerialInputPending()) {
            OF_Serial::SerialProcessingDocked();
        }

        if(FW_Common::dockedSaving ||
           FW_Common::runMode != FW_Const::RunMode_Processing ||
           FW_Common::gunMode != FW_Const::GunMode_Docked) {
            #ifdef USES_DISPLAY
                // Restore the logo on test exit, without replacing another mode's screen.
                if(!FW_Common::dockedSaving &&
                   FW_Common::gunMode == FW_Const::GunMode_Docked)
                    FW_Common::OLED.ScreenModeChange(ExtDisplay::Screen_Docked);
            #endif // USES_DISPLAY
            return;
        }

        if(FW_Common::irPosUpdateTick) {
            FW_Common::irPosUpdateTick = 0;
            FW_Common::GetPosition();
        }
    }
}

// For use with the OpenFIRE app when it connects to this board.
void ExecGunModeDocked()
{
    FW_Common::buttons.ReportDisable();
    FW_Common::buttons.ReleaseAll();

    #ifdef LED_ENABLE
        if(!FW_Common::dockedSaving)
            OF_RGB::LedUpdate(127, 127, 255);
    #endif // LED_ENABLE

    unsigned long tempChecked = millis();
    unsigned long aStickChecked = millis();
    unsigned long currentMillis = millis();

    #ifdef USES_SWITCHES
        // EN: Switches for the Gun Tests (sSwitchStateUpd): sent at once when one changes and
        //     repeated regularly, so an App that just docked or just saved gets them too.
        // IT: Switch per i Gun Tests (sSwitchStateUpd): inviati subito quando uno cambia e
        //     ripetuti a intervalli, cosi' li riceve anche una App appena agganciata o che ha salvato.
        unsigned long switchesChecked = millis();
        unsigned long switchesSent = 0;
        int switchesLast = -1; // nothing sent yet / ancora nulla inviato
    #endif // USES_SWITCHES

    // Board information: version, board name, USB table and the trailer markers, the
    // longest of which is the complete version. 64 bytes were already nearly all used.
    char buf[96];
    bool sendBoardInfo = true;
    for(;;) {
        if(sendBoardInfo) {
            int pos = sprintf(&buf[0], "%.1f"
                                        #ifdef GIT_HASH
                                        "-%s"
                                        #endif // GIT_HASH
                                        , OPENFIRE_VERSION
                                        #ifdef GIT_HASH
                                        , GIT_HASH
                                        #endif // GIT_HASH
                              );
            buf[pos++] = OF_Const::serialTerminator;
            pos += sprintf(&buf[pos], "%s", OPENFIRE_BOARD);
            buf[pos++] = OF_Const::serialTerminator;
            memcpy(&buf[pos], &OF_Prefs::usb, sizeof(OF_Prefs::USBMap_t));
            pos += sizeof(OF_Prefs::USBMap_t);
            if(FW_Common::camNotAvailable) {
                buf[pos++] = OF_Const::serialTerminator;
                buf[pos++] = OF_Const::sError;
            }
            // A wireless pedal answers even though no pin is mapped to it: the App needs to
            // know, or it would describe a working pedal as not connected. Kept after the
            // camera marker, which an App that does not know this one still finds first.
            #if defined(ARDUINO_ARCH_ESP32) && defined(OPENFIRE_WIRELESS_ENABLE)
                if(TinyUSBDevices.is_pedal_wireless) {
                    buf[pos++] = OF_Const::serialTerminator;
                    buf[pos++] = OF_Const::sPedalWireless;
                }
            #endif

            // Complete version of the firmware, 7.0.0 or 7.0.0-beta1 (the same numbers as
            // OPENFIRE_VERSION_STRING, without going through String): the web App uses it
            // to open the page published for this firmware. Like every marker that is not
            // just a flag it carries its own length, so an App that does not know it skips
            // it and still reads what comes after (see sVersionFull in OpenFIREshared.h).
            {
                char version[32];
                const int length = snprintf(version, sizeof(version), "%d.%d.%d%s",
                                            OPENFIRE_VERSION_MAJOR, OPENFIRE_VERSION_MINOR,
                                            OPENFIRE_VERSION_PATCH, OPENFIRE_VERSION_TAIL);
                if(length > 0 && length < (int)sizeof(version) &&
                   pos + 3 + length <= (int)sizeof(buf)) {
                    buf[pos++] = OF_Const::serialTerminator;
                    buf[pos++] = OF_Const::sVersionFull;
                    buf[pos++] = (char)length;
                    memcpy(&buf[pos], version, length);
                    pos += length;
                }
            }

            const bool boardInfoSent = OF_Serial::AppSerialSendResponse(OF_Const::sDock2, buf, (uint8_t)pos);
        
            sendBoardInfo = false;

            // Nobody answered the board information (the App is gone, or the dock
            // bytes did not come from an App): end that session, so it cannot keep
            // the gun docked and the other link (serial / WiFi) refused.
            if(!boardInfoSent) {
                OF_Serial::AppSerialEndUnansweredSession();
                if(FW_Common::gunMode != FW_Const::GunMode_Docked)
                    return;
            }
        }

        currentMillis = millis();

        if(!FW_Common::dockedSaving) {
            FW_Common::buttons.Poll(1);
            AppSendButtonEvents();

            #ifdef USES_SWITCHES
                // EN: Read as in Run mode (main loop): enabled when the contact reads LOW, the other
                //     way round when the input is set as normally closed (invertMask).
                //     Payload: byte 0 = switches read (bit 0 rumble, 1 solenoid, 2 autofire),
                //     byte 1 = those that are enabled.
                // IT: Letti come in modalita' di gioco (loop principale): abilitato quando il contatto
                //     legge LOW, al contrario se l'ingresso e' impostato come normalmente chiuso (invertMask).
                //     Dati: byte 0 = switch letti (bit 0 rumble, 1 solenoide, 2 autofire),
                //     byte 1 = quelli abilitati.
                if(currentMillis - switchesChecked >= 10) {
                    switchesChecked = currentMillis;

                    static const uint8_t switchInputs[3] = {
                        OF_Const::rumbleSwitch, OF_Const::solenoidSwitch, OF_Const::autofireSwitch };
                    uint8_t switchesRead = 0;
                    uint8_t switchesOn = 0;
                    for(uint8_t i = 0; i < 3; ++i) {
                        #ifndef USES_RUMBLE
                            if(switchInputs[i] == OF_Const::rumbleSwitch) continue;
                        #endif // USES_RUMBLE
                        #ifndef USES_SOLENOID
                            if(switchInputs[i] == OF_Const::solenoidSwitch) continue;
                        #endif // USES_SOLENOID
                        const int pin = OF_Prefs::pins[switchInputs[i]];
                        if(pin < 0)
                            continue;
                        switchesRead |= 1 << i;
                        if(!(digitalRead(pin) ^ ((LightgunButtons::invertMask >> switchInputs[i]) & 1)))
                            switchesOn |= 1 << i;
                    }

                    const int switchesNow = switchesRead | (switchesOn << 8);
                    if(switchesNow != switchesLast || currentMillis - switchesSent >= 500) {
                        buf[0] = switchesRead;
                        buf[1] = switchesOn;
                        OF_Serial::AppSerialSendEvent(OF_Const::sSwitchStateUpd, buf, 2);
                        switchesLast = switchesNow;
                        switchesSent = currentMillis;
                    }
                }
            #endif // USES_SWITCHES

            #ifdef USES_TEMP
                if(OF_Prefs::pins[OF_Const::tempPin] > -1) {
                    OF_FFB::TemperatureUpdate();

                    if(currentMillis - tempChecked >= 1000) {
                        buf[0] = OF_FFB::temperatureCurrent;
                        OF_Serial::AppSerialSendEvent(OF_Const::sTemperatureUpd, buf, 1);

                        tempChecked = currentMillis;
                    }
                }
            #endif // USES_TEMP
            
            #ifdef USES_ANALOG
                if(FW_Common::analogIsValid && currentMillis - aStickChecked >= 100) {
                    aStickChecked = currentMillis;

                    #ifdef ARDUINO_ARCH_ESP32
                    // LETTURA HARDWARE (uint16_t per coerenza ADC 12-bit)
                    uint16_t rawX = (uint16_t)analogRead(OF_Prefs::pins[OF_Const::analogX]);
                    uint16_t rawY = (uint16_t)analogRead(OF_Prefs::pins[OF_Const::analogY]);

                    // NORMALIZZAZIONE (Identica alla funzione AnalogStickPoll)
                    uint16_t analogValueX, analogValueY;

                    // Normalizzazione Asse X
                    if (rawX < ANALOG_STICK_DEADZONE_X_MIN) 
                        analogValueX = (uint16_t)map(rawX, 0, ANALOG_STICK_DEADZONE_X_MIN, 0, ANALOG_STICK_CENTER_X);
                    else if (rawX > ANALOG_STICK_DEADZONE_X_MAX) 
                        analogValueX = (uint16_t)map(rawX, ANALOG_STICK_DEADZONE_X_MAX, 4095, ANALOG_STICK_CENTER_X, 4095);
                    else 
                        analogValueX = ANALOG_STICK_CENTER_X;

                    // Normalizzazione Asse Y
                    if (rawY < ANALOG_STICK_DEADZONE_Y_MIN) 
                        analogValueY = (uint16_t)map(rawY, 0, ANALOG_STICK_DEADZONE_Y_MIN, 0, ANALOG_STICK_CENTER_Y);
                    else if (rawY > ANALOG_STICK_DEADZONE_Y_MAX) 
                        analogValueY = (uint16_t)map(rawY, ANALOG_STICK_DEADZONE_Y_MAX, 4095, ANALOG_STICK_CENTER_Y, 4095);
                    else 
                        analogValueY = ANALOG_STICK_CENTER_Y;
                    #else  // rp2040                
                    // Leggiamo il valore puro dall'ADC (0-4095)
                    uint16_t analogValueX = analogRead(OF_Prefs::pins[OF_Const::analogX]);
                    uint16_t analogValueY = analogRead(OF_Prefs::pins[OF_Const::analogY]);
                    #endif // esp32/rp2040

                    // Same optional inversion as AnalogStickPoll(), so the test view shows
                    // the direction actually sent. / Stessa inversione opzionale di
                    // AnalogStickPoll(): il test mostra la direzione realmente inviata.
                    #ifdef ARDUINO_ARCH_ESP32
                    // The resting centre stays exactly at the centre. / Il centro a riposo resta esatto.
                    if(OF_Prefs::toggles[OF_Const::analogInvertX] && analogValueX != ANALOG_STICK_CENTER_X) analogValueX = (uint16_t)(4095 - analogValueX);
                    if(OF_Prefs::toggles[OF_Const::analogInvertY] && analogValueY != ANALOG_STICK_CENTER_Y) analogValueY = (uint16_t)(4095 - analogValueY);
                    #else  // rp2040
                    if(OF_Prefs::toggles[OF_Const::analogInvertX]) analogValueX = (uint16_t)(4095 - analogValueX);
                    if(OF_Prefs::toggles[OF_Const::analogInvertY]) analogValueY = (uint16_t)(4095 - analogValueY);
                    #endif // esp32/rp2040
                    
                    memcpy(&buf[0], (uint8_t*)&analogValueX, sizeof(uint16_t));
                    memcpy(&buf[2], (uint8_t*)&analogValueY, sizeof(uint16_t));
                    OF_Serial::AppSerialSendEvent(OF_Const::sAnalogPosUpd, buf, 4);
                }
            #endif // USES_ANALOG
        }

        if(OF_Serial::AppSerialInputPending()) {
            const uint32_t sessionBefore = OF_Serial::AppSerialSessionId();
            OF_Serial::SerialProcessingDocked();
            // Stay here during recovery: returning to the first-boot caller
            // could resume initialization with a partly updated configuration.
            // A session that replaced an abandoned one also needs board info.
            if(OF_Serial::AppSerialSessionIsActive() &&
               OF_Serial::AppSerialSessionId() != sessionBefore)
                sendBoardInfo = true;
        }

        if(FW_Common::gunMode != FW_Const::GunMode_Docked)
            return;

        if(!FW_Common::dockedSaving &&
           FW_Common::runMode == FW_Const::RunMode_Processing)
            ExecRunModeProcessing();
    }
}

// wait up to given amount of time for no buttons to be pressed before setting the mode
void SetModeWaitNoButtons(const FW_Const::GunMode_e &newMode, const unsigned long &maxWait)
{
    unsigned long ms = millis();
    while(FW_Common::buttons.debounced && (millis() - ms < maxWait))
        FW_Common::buttons.Poll(1);

    FW_Common::SetMode(newMode);
}

// Handles events when trigger is pulled/held
void TriggerFire()
{
    if(!FW_Common::buttons.offScreen) {
        if(!triggerHidPressed) {
            if(FW_Common::buttons.analogOutput) // this should only ever be gamepad outputs
                Gamepad16.press(LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportCode3);
            else switch(LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportType) {
                case LightgunButtons::ReportType_Mouse:   AbsMouse5.press(LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportCode); break;
                case LightgunButtons::ReportType_Keyboard: Keyboard.press(LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportCode); break;
                case LightgunButtons::ReportType_Gamepad: Gamepad16.press(LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportCode); break;
                default: break;
            }
            FW_Common::triggerPressedOffscreen = false;
            triggerHidPressed = true;
        }

        if(!OF_Serial::serialMode && 
           !bitRead(FW_Common::buttons.debounced, FW_Const::BtnIdx_Start) &&
           !bitRead(FW_Common::buttons.debounced, FW_Const::BtnIdx_Select))
            OF_FFB::FFBOnScreen();
        else if(!OF_Serial::serialMode) {                    // Start or Select held: no new effects, but end the running ones.
            if(OF_FFB::GetSolenoid())
                OF_FFB::SetSolenoid(LOW);
            if(OF_FFB::rumbleHappening)
                OF_FFB::RumbleActivation();
        }
    // We're shooting outside of the screen boundaries!
    } else {  
        // If we are in offscreen button mode (and aren't dragging a shot offscreen)
        if(!triggerHidPressed) {
            if(FW_Common::buttons.analogOutput) // always uses the same button
                Gamepad16.press(LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportCode3);
            else switch(LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportType2) {
                case LightgunButtons::ReportType_Mouse:   AbsMouse5.press(LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportCode2); break;
                case LightgunButtons::ReportType_Keyboard: Keyboard.press(LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportCode2); break;
                case LightgunButtons::ReportType_Gamepad: Gamepad16.press(LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportCode2); break;
                default: break;
            }

            FW_Common::triggerPressedOffscreen = true;
            triggerHidPressed = true;
        }

        if(!OF_Serial::serialMode) OF_FFB::FFBOffScreen();
    }
    OF_FFB::triggerHeld = true;
}

// Handles events when trigger is released
void TriggerNotFire()
{
    if(triggerHidPressed) {
        if(FW_Common::buttons.analogOutput)
            Gamepad16.release(LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportCode3);
        else if(FW_Common::triggerPressedOffscreen) {
            switch(LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportType2) {
                case LightgunButtons::ReportType_Mouse:   AbsMouse5.release(LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportCode2); break;
                case LightgunButtons::ReportType_Keyboard: Keyboard.release(LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportCode2); break;
                case LightgunButtons::ReportType_Gamepad: Gamepad16.release(LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportCode2); break;
                default: break;
            }
            FW_Common::triggerPressedOffscreen = false;
        } else {
            switch(LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportType) {
                case LightgunButtons::ReportType_Mouse:   AbsMouse5.release(LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportCode); break;
                case LightgunButtons::ReportType_Keyboard: Keyboard.release(LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportCode); break;
                case LightgunButtons::ReportType_Gamepad: Gamepad16.release(LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportCode); break;
                default: break;
            }
        }
    }

    triggerHidPressed = false;
    OF_FFB::triggerHeld = false;

    if(!OF_Serial::serialMode) OF_FFB::FFBRelease();
}

#ifdef USES_ANALOG


#ifdef ARDUINO_ARCH_ESP32 
// =================== [ESP32_PORT] ========== optimized function with calibration / funzione ottimizzata con calibrazione
void AnalogStickPoll()
{
    // 1. READ HARDWARE / LETTURA HARDWARE
    uint16_t rawX = (uint16_t)analogRead(OF_Prefs::pins[OF_Const::analogX]);
    uint16_t rawY = (uint16_t)analogRead(OF_Prefs::pins[OF_Const::analogY]);
    
    uint16_t analogValueX, analogValueY;

    // 2. PROPORTIONAL NORMALIZATION / NORMALIZZAZIONE PROPORZIONALE
    // The "filter" that corrects physical defects and creates a perfect 0-2048-4095 axis.
    // /
    // Il "filtro" che cura i difetti fisici e crea un asse 0-2048-4095 perfetto
    if (rawX < ANALOG_STICK_DEADZONE_X_MIN) {
        analogValueX = (uint16_t)map(rawX, 0, ANALOG_STICK_DEADZONE_X_MIN, 0, ANALOG_STICK_CENTER_X);
    } else if (rawX > ANALOG_STICK_DEADZONE_X_MAX) {
        analogValueX = (uint16_t)map(rawX, ANALOG_STICK_DEADZONE_X_MAX, 4095, ANALOG_STICK_CENTER_X, 4095);
    } else {
        analogValueX = ANALOG_STICK_CENTER_X; 
    }

    if (rawY < ANALOG_STICK_DEADZONE_Y_MIN) {
        analogValueY = (uint16_t)map(rawY, 0, ANALOG_STICK_DEADZONE_Y_MIN, 0, ANALOG_STICK_CENTER_Y);
    } else if (rawY > ANALOG_STICK_DEADZONE_Y_MAX) {
        analogValueY = (uint16_t)map(rawY, ANALOG_STICK_DEADZONE_Y_MAX, 4095, ANALOG_STICK_CENTER_Y, 4095);
    } else {
        analogValueY = ANALOG_STICK_CENTER_Y;
    }

    // 2b. OPTIONAL AXIS INVERSION / INVERSIONE OPZIONALE DEGLI ASSI
    // For sticks wired or mounted the other way round. Applied before every output,
    // so stick, D-pad, arrow keys and the test view all follow the same direction.
    // /
    // Per stick collegati o montati al contrario. Applicata prima di ogni uscita:
    // stick, D-pad, frecce e test seguono tutti la stessa direzione.
    // The resting centre stays exactly at the centre. / Il centro a riposo resta esatto.
    if(OF_Prefs::toggles[OF_Const::analogInvertX] && analogValueX != ANALOG_STICK_CENTER_X) analogValueX = (uint16_t)(4095 - analogValueX);
    if(OF_Prefs::toggles[OF_Const::analogInvertY] && analogValueY != ANALOG_STICK_CENTER_Y) analogValueY = (uint16_t)(4095 - analogValueY);

    // 3. OUTPUT MANAGEMENT / GESTIONE OUTPUT
    if(OF_Prefs::settings[OF_Const::analogMode] == OF_Const::analogModeStick) {
        Gamepad16.moveStick(analogValueX, analogValueY);
    } 
    else {
        uint32_t newPos = 0;
        // Digital Mode (D-Pad / Keyboard)
        // Using analogValueX/Y, the thresholds are fixed, safe, and symmetrical. 
        // No casting, no underflow, no stuck keys.
        // /
        // Modalità Digitale (D-Pad / Tastiera)
        // Usando analogValueX/Y le soglie sono fisse, sicure e simmetriche.
        // Niente cast, niente underflow, nessun tasto bloccato.

        // Directions assume the default inverted axes; the AnalogInvertX/Y toggles are applied above.
        // would this also benefit from custom Analog->Digital deadzone?

        if(analogValueY < 1200)      newPos = 2; // down
        else if(analogValueY > 2900) newPos = 1; // up

        if(analogValueX < 1200)      newPos |= 8; // right
        else if(analogValueX > 2900) newPos |= 4; // left

        switch(OF_Prefs::settings[OF_Const::analogMode]) {
            case OF_Const::analogModeDpad: 
                Gamepad16.padUpdate(FW_Common::buttons.PadMaskConvert(newPos)); 
                break;

            case OF_Const::analogModeKeys: {
                // After a ReleaseAll() the arrows are no longer pressed: forget the last direction, so the ones still held are pressed again.
                static uint32_t releaseAllSeen = 0;
                if(releaseAllSeen != FW_Common::buttons.releaseAllCount) {
                    releaseAllSeen = FW_Common::buttons.releaseAllCount;
                    FW_Common::aStickADCLastPos = 0;
                }
                if(FW_Common::aStickADCLastPos != newPos) {
                    for(int i = 0; i < 4; ++i) {
                        uint8_t bit = 1 << i;
                        // Release
                        if((FW_Common::aStickADCLastPos & bit) && !(newPos & bit)) {
                            Keyboard.release(KEY_UP_ARROW - i);
                        }
                        // Press
                        if(!(FW_Common::aStickADCLastPos & bit) && (newPos & bit)) {
                            Keyboard.press(KEY_UP_ARROW - i);
                        }
                    }
                }
                break; }
        }
        FW_Common::aStickADCLastPos = newPos;
    }
}
// =========== [ESP32_PORT] END optimized function with calibration / fine funzione ottimizzata con calibrazione =======================
#else // rp2040
void AnalogStickPoll()
{
    int analogValueX = analogRead(OF_Prefs::pins[OF_Const::analogX]);
    int analogValueY = analogRead(OF_Prefs::pins[OF_Const::analogY]);

    // Optional axis inversion, as on ESP32. / Inversione opzionale degli assi, come su ESP32.
    if(OF_Prefs::toggles[OF_Const::analogInvertX]) analogValueX = 4095 - analogValueX;
    if(OF_Prefs::toggles[OF_Const::analogInvertY]) analogValueY = 4095 - analogValueY;
    
    if(OF_Prefs::settings[OF_Const::analogMode] == OF_Const::analogModeStick) {
        // Analog stick deadzone should help mitigate overwriting USB commands for the other input channels.
        if((analogValueX < 1900 || analogValueX > 2200) ||
        (analogValueY < 1900 || analogValueY > 2200)) {
            Gamepad16.moveStick(analogValueX, analogValueY);
        } else {
            // Duplicate coords won't be reported, so no worries.
            Gamepad16.moveStick(2048, 2048);
        }
    } else {
        uint32_t newPos = 0;

        // Directions assume the default inverted axes; the AnalogInvertX/Y toggles are applied above.
        // would this also benefit from custom Analog->Digital deadzone?
        if(analogValueY < 1200)
            newPos = 2; // down
        else if(analogValueY > 2900)
            newPos = 1; // up

        if(analogValueX < 1200)
            newPos |= 8; // right
        else if(analogValueX > 2900)
            newPos |= 4; // left

        switch(OF_Prefs::settings[OF_Const::analogMode]) {
        case OF_Const::analogModeDpad: Gamepad16.padUpdate(FW_Common::buttons.PadMaskConvert(newPos)); break;
        case OF_Const::analogModeKeys:
            if(FW_Common::aStickADCLastPos ^ newPos) {
                for(int i = 0; i < 4; ++i) {
                    if(FW_Common::aStickADCLastPos ^ newPos & 1 << i)
                        Keyboard.release(KEY_UP_ARROW-i);
                }
            }
            for(int i = 0; i < 4; ++i) {
                if(newPos & 1 << i)
                    Keyboard.press(KEY_UP_ARROW-i);
            }
            break;
        }
        FW_Common::aStickADCLastPos = newPos;
    }
        
}
#endif //ARDUINO_ARCH_ESP32 

#endif // USES_ANALOG

void SendEscapeKey()
{
    Keyboard.press(KEY_ESC);  // [ESP32_PORT] non corrisponde a HID_KEY_ESCAPE, ma lasciato come impostato
    Keyboard.report();
    delay(20);  // wait a bit so it registers on the PC.
    Keyboard.release(KEY_ESC); // [ESP32_PORT] non corrisponde a HID_KEY_ESCAPE, ma lasciato come impostato
    Keyboard.report();
    lastUSBpoll = millis();
}

// Simple Pause Menu scrolling function
// Bool determines if it's incrementing or decrementing the list
// LEDs update according to the setting being scrolled onto, if any.
void SetPauseModeSelection(const bool &isIncrement)
{
    if(isIncrement) {
        if(FW_Common::pauseModeSelection == FW_Const::PauseMode_EscapeSignal) {
            FW_Common::pauseModeSelection = FW_Const::PauseMode_Calibrate;
        } else {
            FW_Common::pauseModeSelection++;
            // If we use switches, and they ARE mapped to valid pins,
            // then skip over the manual toggle options.
            #ifdef USES_SWITCHES
                #ifdef USES_RUMBLE
                    if(FW_Common::pauseModeSelection == FW_Const::PauseMode_RumbleToggle &&
                    (OF_Prefs::pins[OF_Const::rumbleSwitch] >= 0 || OF_Prefs::pins[OF_Const::rumblePin] == -1)) {
                        FW_Common::pauseModeSelection++;
                    }
                #endif // USES_RUMBLE
                #ifdef USES_SOLENOID
                    if(FW_Common::pauseModeSelection == FW_Const::PauseMode_SolenoidToggle &&
                    (OF_Prefs::pins[OF_Const::solenoidSwitch] >= 0 || OF_Prefs::pins[OF_Const::solenoidPin] == -1)) {
                        FW_Common::pauseModeSelection++;
                    }
                #endif // USES_SOLENOID
            #else
                #ifdef USES_RUMBLE
                    if(FW_Common::pauseModeSelection == FW_Const::PauseMode_RumbleToggle &&
                    !(OF_Prefs::pins[OF_Const::rumblePin] >= 0)) {
                        FW_Common::pauseModeSelection++;
                    }
                #endif // USES_RUMBLE
                #ifdef USES_SOLENOID
                    if(FW_Common::pauseModeSelection == FW_Const::PauseMode_SolenoidToggle &&
                    !(OF_Prefs::pins[OF_Const::solenoidPin] >= 0)) {
                        FW_Common::pauseModeSelection++;
                    }
                #endif // USES_SOLENOID
            #endif // USES_SWITCHES
        }
    } else {
        if(FW_Common::pauseModeSelection == FW_Const::PauseMode_Calibrate) {
            FW_Common::pauseModeSelection = FW_Const::PauseMode_EscapeSignal;
        } else {
            FW_Common::pauseModeSelection--;
            #ifdef USES_SWITCHES
                #ifdef USES_SOLENOID
                    if(FW_Common::pauseModeSelection == FW_Const::PauseMode_SolenoidToggle &&
                    (OF_Prefs::pins[OF_Const::solenoidSwitch] >= 0 || OF_Prefs::pins[OF_Const::solenoidPin] == -1)) {
                        FW_Common::pauseModeSelection--;
                    }
                #endif // USES_SOLENOID
                #ifdef USES_RUMBLE
                    if(FW_Common::pauseModeSelection == FW_Const::PauseMode_RumbleToggle &&
                    (OF_Prefs::pins[OF_Const::rumbleSwitch] >= 0 || OF_Prefs::pins[OF_Const::rumblePin] == -1)) {
                        FW_Common::pauseModeSelection--;
                    }
                #endif // USES_RUMBLE
            #else
                #ifdef USES_SOLENOID
                    if(FW_Common::pauseModeSelection == FW_Const::PauseMode_SolenoidToggle &&
                    !(OF_Prefs::pins[OF_Const::solenoidPin] >= 0)) {
                        FW_Common::pauseModeSelection--;
                    }
                #endif // USES_SOLENOID
                #ifdef USES_RUMBLE
                    if(FW_Common::pauseModeSelection == FW_Const::PauseMode_RumbleToggle &&
                    !(OF_Prefs::pins[OF_Const::rumblePin] >= 0)) {
                        FW_Common::pauseModeSelection--;
                    }
                #endif // USES_RUMBLE
            #endif // USES_SWITCHES
        }
    }

    switch(FW_Common::pauseModeSelection) {
        case FW_Const::PauseMode_Calibrate:
          Serial.println("Selecting: Calibrate current profile");
          #ifdef LED_ENABLE
              OF_RGB::LedUpdate(255,0,0);
          #endif // LED_ENABLE
          break;
        case FW_Const::PauseMode_ProfileSelect:
          Serial.println("Selecting: Switch profile");
          #ifdef LED_ENABLE
              OF_RGB::LedUpdate(200,50,0);
          #endif // LED_ENABLE
          break;
        case FW_Const::PauseMode_OutputMode:
          Serial.println("Selecting: Switch output mode");
          #ifdef LED_ENABLE
              OF_RGB::LedUpdate(0,100,200);
          #endif // LED_ENABLE
          break;
        case FW_Const::PauseMode_Save:
          Serial.println("Selecting: Save Settings");
          #ifdef LED_ENABLE
              OF_RGB::LedUpdate(155,100,0);
          #endif // LED_ENABLE
          break;
        #ifdef USES_RUMBLE
        case FW_Const::PauseMode_RumbleToggle:
          Serial.println("Selecting: Toggle rumble On/Off");
          #ifdef LED_ENABLE
              OF_RGB::LedUpdate(100,155,0);
          #endif // LED_ENABLE
          break;
        #endif // USES_RUMBLE
        #ifdef USES_SOLENOID
        case FW_Const::PauseMode_SolenoidToggle:
          Serial.println("Selecting: Toggle solenoid On/Off");
          #ifdef LED_ENABLE
              OF_RGB::LedUpdate(55,200,0);
          #endif // LED_ENABLE
          break;
        #endif // USES_SOLENOID
        /*#ifdef USES_SOLENOID
        case FW_Const::PauseMode_BurstFireToggle:
          Serial.println("Selecting: Toggle burst-firing mode");
          #ifdef LED_ENABLE
              OF_RGB::LedUpdate(0,255,0);
          #endif // LED_ENABLE
          break;
        #endif // USES_SOLENOID
        */
        case FW_Const::PauseMode_EscapeSignal:
          Serial.println("Selecting: Send Escape key signal");
          #ifdef LED_ENABLE
              OF_RGB::LedUpdate(150,0,150);
          #endif // LED_ENABLE
          break;
        /*case FW_Const::PauseMode_Exit:
          Serial.println("Selecting: Exit pause mode");
          break;
        */
        default:
          Serial.println("YOU'RE NOT SUPPOSED TO BE SEEING THIS");
          break;
    }
    #ifdef USES_DISPLAY
        FW_Common::OLED.PauseListUpdate(FW_Common::pauseModeSelection);
    #endif // USES_DISPLAY
}

// Simple Pause Mode - scrolls up/down profiles list
// Bool determines if it's incrementing or decrementing the list
// LEDs update according to the profile being scrolled on, if any.
void SetProfileSelection(const bool &isIncrement)
{
    if(isIncrement) {
        if(profileModeSelection >= PROFILE_COUNT - 1)
            profileModeSelection = 0;
        else profileModeSelection++;
    } else {
        if(profileModeSelection <= 0)
            profileModeSelection = PROFILE_COUNT - 1;
        else profileModeSelection--;
    }

    #ifdef LED_ENABLE
        OF_RGB::SetLedPackedColor(OF_Prefs::profiles[profileModeSelection].color);
    #endif // LED_ENABLE

    #ifdef USES_DISPLAY
        FW_Common::OLED.PauseProfileUpdate(profileModeSelection, OF_Prefs::profiles[0].name, OF_Prefs::profiles[1].name, OF_Prefs::profiles[2].name, OF_Prefs::profiles[3].name);
    #endif // USES_DISPLAY

    Serial.print("Selecting profile: ");
    Serial.println(OF_Prefs::profiles[profileModeSelection].name);

    return;
}

void SelectCalProfileFromBtnMask(const uint32_t &mask)
{
    // only check if buttons are set in the mask
    if(!mask)
        return;

    for(uint i = 1; i <= PROFILE_COUNT; ++i) {
        if(bitRead(mask, i)) {
            FW_Common::SelectCalProfile(i-1);
            return;
        }
    }
}

// Simple Pause Mode - scrolls up/down output modes list
// Bool determines if it's incrementing or decrementing the list
void SetOutputModeSelection(const bool &isIncrement)
{
    if(isIncrement) {
        if(outputModeSelection >= FW_Const::OutputModeCount - 1)
            outputModeSelection = 0;
        else outputModeSelection++;
    } else {
        if(outputModeSelection == 0)
            outputModeSelection = FW_Const::OutputModeCount - 1;
        else outputModeSelection--;
    }

    #ifdef LED_ENABLE
        OutputModeLed(outputModeSelection);
    #endif // LED_ENABLE

    #ifdef USES_DISPLAY
        FW_Common::OLED.PauseOutputModeUpdate(outputModeSelection, FW_Common::GetOutputMode());
    #endif // USES_DISPLAY

    if(!OF_Serial::serialMode) {
        Serial.print("Selecting output mode: ");
        Serial.println(FW_Const::OutputModeLabels[outputModeSelection]);
    }
}

// Pause mode output switch (absolute mouse / gamepad right stick / gamepad left stick),
// the same as the serial M0xN command: it lasts until the gun is switched off or
// something switches it again, the startup output stays the one set in the App.
void OutputModeChange(const uint8_t &mode)
{
    if(mode >= FW_Const::OutputModeCount)
        return;

    FW_Common::SetOutputMode(mode);
    FW_Common::buttons.ReleaseAll();

    if(!OF_Serial::serialMode) {
        Serial.print("Output mode: ");
        Serial.println(FW_Const::OutputModeLabels[mode]);
    }

    #ifdef USES_DISPLAY
        FW_Common::OLED.TopPanelUpdate(FW_Const::OutputModeLabels[mode]);
    #endif // USES_DISPLAY

    #ifdef LED_ENABLE
        for(uint32_t i = 0; i < 2; ++i) {
            OutputModeLed(mode);
            delay(150);
            OF_RGB::LedOff();
            delay(100);
        }
        OF_RGB::SetLedPackedColor(OF_Prefs::profiles[OF_Prefs::currentProfile].color);
    #elif defined(USES_DISPLAY)
        delay(500); // keep the message readable
    #endif // LED_ENABLE

    #ifdef USES_DISPLAY
        FW_Common::OLED.TopPanelUpdate("Using ", OF_Prefs::profiles[OF_Prefs::currentProfile].name);
    #endif // USES_DISPLAY
}

#ifdef LED_ENABLE
// LED colour of each output mode in the pause menus
void OutputModeLed(const uint8_t &mode)
{
    switch(mode) {
    case OF_Const::bootOutputGamepadRight:
        OF_RGB::SetLedPackedColor(WikiColor::Blue);
        break;
    case OF_Const::bootOutputGamepadLeft:
        OF_RGB::SetLedPackedColor(WikiColor::Cyan);
        break;
    default:
        OF_RGB::SetLedPackedColor(WikiColor::Green);
        break;
    }
}
#endif // LED_ENABLE

void IncreaseIrSensitivity(const uint32_t &sens)
{
    if(sens < OpenFIRECamera::Sensitivity_Max)
        FW_Common::SetIrSensitivity(sens+1);
}

void DecreaseIrSensitivity(const uint32_t &sens)
{
    if(sens > OpenFIRECamera::Sensitivity_Min)
        FW_Common::SetIrSensitivity(sens-1);
}

/*
// applies loaded screen calibration profile
bool SelectCalPrefs(unsigned int profile)
{
    if(profile >= PROFILE_COUNT) {
        return false;
    }

    // if center values are set, assume profile is populated
    if(OF_Prefs::profiles[profile].xCenter && OF_Prefs::profiles[profile].yCenter) {
        xCenter = OF_Prefs::profiles[profile].xCenter;
        yCenter = OF_Prefs::profiles[profile].yCenter;
        
        // 0 scale will be ignored
        if(OF_Prefs::profiles[profile].xScale) {
            xScale = CalScalePrefToFloat(OF_Prefs::profiles[profile].xScale);
        }
        if(OF_Prefs::profiles[profile].yScale) {
            yScale = CalScalePrefToFloat(OF_Prefs::profiles[profile].yScale);
        }
        return true;
    }
    return false;
}
*/

/*
// Unused since runtime burst fire toggle was removed from pause mode, and is accessed from the serial command M8x1
void BurstFireToggle()
{
    burstFireActive = !burstFireActive;                           // Toggle burst fire mode.
    if(burstFireActive) {  // Did we flick it on?
        Serial.println("Burst firing enabled!");
        #ifdef LED_ENABLE
            OF_RGB::SetLedPackedColor(WikiColor::Orange);
        #endif
        #ifdef USES_SOLENOID
            for(byte i = 0; i < 4; ++i) {
                digitalWrite(solenoidPin, HIGH);                  // Demonstrate it by flicking the solenoid on/off three times!
                delay(OF_Prefs::settings[OF_Const::solenoidFastInterval]);                      // (at a fixed rate to distinguish it from autofire speed toggles)
                digitalWrite(solenoidPin, LOW);
                delay(OF_Prefs::settings[OF_Const::solenoidFastInterval] * 2);
            }
        #endif // USES_SOLENOID
        #ifdef LED_ENABLE
            OF_RGB::SetLedPackedColor(OF_Prefs::profiles[OF_Prefs::currentProfile].color);// And reset the LED back to pause mode color
        #endif // LED_ENABLE
        return;
    } else {  // Or we flicked it off.
        Serial.println("Burst firing disabled!");
        #ifdef LED_ENABLE
            OF_RGB::SetLedPackedColor(WikiColor::Orange);
        #endif // LED_ENABLE
        #ifdef USES_SOLENOID
            digitalWrite(solenoidPin, HIGH);                      // Just hold it on for a second.
            delay(300);
            digitalWrite(solenoidPin, LOW);                       // Then off.
        #endif // USES_SOLENOID
        #ifdef LED_ENABLE
            OF_RGB::SetLedPackedColor(OF_Prefs::profiles[OF_Prefs::currentProfile].color);// And reset the LED back to pause mode color
        #endif // LED_ENABLE
        return;
    }
}
*/

#ifdef USES_RUMBLE
// Pause mode rumble enabling widget
// Does a cute rumble pattern when on, or blinks LEDs (if any)
void RumbleToggle()
{
    OF_Prefs::toggles[OF_Const::rumble] = !OF_Prefs::toggles[OF_Const::rumble];
    FW_Common::stateFlags |= FW_Const::StateFlag_SavePreferencesEn;  // Changed: allow saving it again in this pause.
    if(OF_Prefs::toggles[OF_Const::rumble]) {
        if(!OF_Serial::serialMode) 
            Serial.println("Rumble enabled!");

        #ifdef USES_DISPLAY
            FW_Common::OLED.TopPanelUpdate("Toggling Rumble ON");
        #endif // USES_DISPLAY

        #ifdef LED_ENABLE
            OF_RGB::SetLedPackedColor(WikiColor::Salmon);
        #endif // LED_ENABLE

        
        #ifdef ARDUINO_ARCH_ESP32  // [ESP32_PORT] per ESP32
            analogWrite(OF_Prefs::pins[OF_Const::rumblePin], 255);       // Pulse the motor on to notify the user,
            delay(300);                                               // Hold that,
            analogWrite(OF_Prefs::pins[OF_Const::rumblePin], 0);        // Then turn off,
        #else // rp2040
        digitalWrite(OF_Prefs::pins[OF_Const::rumblePin], HIGH);       // Pulse the motor on to notify the user,
        delay(300);                                               // Hold that,
        digitalWrite(OF_Prefs::pins[OF_Const::rumblePin], LOW);        // Then turn off,
        #endif

        #ifdef LED_ENABLE
            OF_RGB::SetLedPackedColor(OF_Prefs::profiles[OF_Prefs::currentProfile].color);// And reset the LED back to pause mode color
        #endif // LED_ENABLE
    } else {                                                      // Or if we're turning it OFF,
        if(!OF_Serial::serialMode) 
            Serial.println("Rumble disabled!");

        #ifdef USES_DISPLAY
            FW_Common::OLED.TopPanelUpdate("Toggling Rumble OFF");
        #endif // USES_DISPLAY

        #ifdef LED_ENABLE
            OF_RGB::SetLedPackedColor(WikiColor::Salmon);                 // Set a color,
            delay(150);                                           // Keep it on,
            OF_RGB::LedOff();                                             // Flicker it off
            delay(100);                                           // for a bit,
            OF_RGB::SetLedPackedColor(WikiColor::Salmon);                 // Flicker it back on
            delay(150);                                           // for a bit,
            OF_RGB::LedOff();                                             // And turn it back off
            delay(200);                                           // for a bit,
            OF_RGB::SetLedPackedColor(OF_Prefs::profiles[OF_Prefs::currentProfile].color);// And reset the LED back to pause mode color
        #endif // LED_ENABLE
    }

    #ifdef USES_DISPLAY
        FW_Common::OLED.TopPanelUpdate("Using ", OF_Prefs::profiles[OF_Prefs::currentProfile].name);
    #endif // USES_DISPLAY
}
#endif // USES_RUMBLE

#ifdef USES_SOLENOID
// Pause mode solenoid enabling widget
// Does a cute solenoid engagement, or blinks LEDs (if any)
void SolenoidToggle()
{
    OF_Prefs::toggles[OF_Const::solenoid] = !OF_Prefs::toggles[OF_Const::solenoid];                             // Toggle
    FW_Common::stateFlags |= FW_Const::StateFlag_SavePreferencesEn;  // Changed: allow saving it again in this pause.
    if(OF_Prefs::toggles[OF_Const::solenoid]) {                                          // If we turned ON this mode,
        if(!OF_Serial::serialMode)
            Serial.println("Solenoid enabled!");

        #ifdef USES_DISPLAY
            FW_Common::OLED.TopPanelUpdate("Toggling Solenoid ON");
        #endif // USES_DISPLAY

        #ifdef LED_ENABLE
            OF_RGB::SetLedPackedColor(WikiColor::Yellow);                 // Set a color,
        #endif // LED_ENABLE

        if(!(OF_Prefs::pins[OF_Const::tempPin] >= 0 && OF_FFB::tempStatus == OF_FFB::Temp_Fatal))
            OF_FFB::SetSolenoid(HIGH);                      // Engage the solenoid on to notify the user (not if too hot or sensor fault / non se troppo caldo o sensore guasto),
        delay(300);                                               // Hold it that way for a bit,
        OF_FFB::SetSolenoid(LOW);                           // Release it,

        #ifdef LED_ENABLE
            OF_RGB::SetLedPackedColor(OF_Prefs::profiles[OF_Prefs::currentProfile].color);    // And reset the LED back to pause mode color
        #endif // LED_ENABLE

    } else {                                                      // Or if we're turning it OFF,
        if(!OF_Serial::serialMode)
            Serial.println("Solenoid disabled!");

        #ifdef USES_DISPLAY
            FW_Common::OLED.TopPanelUpdate("Toggling Solenoid OFF");
        #endif // USES_DISPLAY

        #ifdef LED_ENABLE
            OF_RGB::SetLedPackedColor(WikiColor::Yellow);                 // Set a color,
            delay(150);                                           // Keep it on,
            OF_RGB::LedOff();                                             // Flicker it off
            delay(100);                                           // for a bit,
            OF_RGB::SetLedPackedColor(WikiColor::Yellow);                 // Flicker it back on
            delay(150);                                           // for a bit,
            OF_RGB::LedOff();                                             // And turn it back off
            delay(200);                                           // for a bit,
            OF_RGB::SetLedPackedColor(OF_Prefs::profiles[OF_Prefs::currentProfile].color);// And reset the LED back to pause mode color
        #endif // LED_ENABLE
    }

    #ifdef USES_DISPLAY
        FW_Common::OLED.TopPanelUpdate("Using ", OF_Prefs::profiles[OF_Prefs::currentProfile].name);
    #endif // USES_DISPLAY
}
#endif // USES_SOLENOID
