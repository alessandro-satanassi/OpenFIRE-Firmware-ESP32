<a id="english-version"></a>

[Back to Home](../README.md#english-version) / **Scope Dongle Firmware**

<p align="center">
  <a href="#english-version"><img src="../docs/img/gb.png" width="20" alt="English"> English Version</a> &nbsp;•&nbsp; <a href="#versione-italiana"><img src="../docs/img/it.png" width="20" alt="Italiano"> Versione Italiana</a>
</p>

# Scope Dongle Firmware (ESP32-C5)

<p align="center">
  <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/releases"><img src="https://img.shields.io/github/v/release/alessandro-satanassi/OpenFIRE-Firmware-ESP32?include_prereleases&style=flat-square&color=007ec6&label=latest%20version" alt="Latest Version"></a> <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/tree/main/scope_dongle"><img src="https://img.shields.io/github/languages/top/alessandro-satanassi/OpenFIRE-Firmware-ESP32?style=flat-square&color=success" alt="Top Language"></a> <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/tree/main/scope_dongle"><img src="https://img.shields.io/badge/Platform-PlatformIO-orange?style=flat-square&logo=platformio" alt="PlatformIO"></a> <a href="../README.md#community-support-english"><img src="https://img.shields.io/badge/Discord-Community-5865F2?style=flat-square&logo=discord&logoColor=white" alt="Discord Community"></a> <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/blob/main/LICENSE"><img src="https://img.shields.io/github/license/alessandro-satanassi/OpenFIRE-Firmware-ESP32?style=flat-square" alt="License"></a>
</p>

<p align="center">
  <img src="docs/img/copertina_scope_dongle.jpg" alt="OpenFIRE Firmware ESP32 Scope Dongle" width="100%">
</p>

---
> **Hardware sponsored by [PCBWay](https://www.pcbway.com)**
---

The **Scope Dongle** is the USB wireless transmitter that sends live video from your PC to the **[OpenFIRE Scope](../scope/README.md)** mounted on your lightgun. Plug it into a USB port on your computer, start the **[OpenFIRE Scope Daemon](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon)** (download it and run it on the PC: **[https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest)**), switch on your gun with the Scope, and the two pair automatically over **Wi-Fi 6 at 5 GHz**.

Each Scope Dongle pairs exclusively with one Scope and picks the cleanest 5 GHz channel by itself (`36, 40, 44, 48`), so you can run up to **4 players simultaneously** without interference — completely separate from the 2.4 GHz radio used by the lightgun itself.

## Supported Hardware and Wiring

The Scope Dongle is based on the tiny **Waveshare ESP32-C5-ZERO** board (4 MB Flash, Wi-Fi 6 5 GHz). It connects to the PC with a standard USB-C data cable, which carries both power and video data (no drivers needed on Windows 10/11, Linux or macOS).

It also runs on the **LILYGO T-Dongle-C5** (16 MB Flash, built-in 0.96" ST7735 display, USB-A plug): no wiring and no soldering, just flash it and plug it straight into the PC (see [LILYGO T-Dongle-C5](#lilygo-t-dongle-c5-integrated-display) below).

* **Without display (no soldering):** just flash the firmware onto the Waveshare ESP32-C5-ZERO and plug it into the PC — it works out of the box.
* **With optional display:** you can wire a small **0.96-inch ST7735 IPS colour display** to see the 5 GHz channel and the paired player (`FREE` or `P1`–`P4`) at a glance.

**Antenna:** keep a small clear area around the board's 5 GHz antenna (the small red ceramic antenna at the bottom of the Waveshare ESP32-C5-ZERO). Do not route wires over it or right next to it, and do not cover it with metal: wires touching the antenna greatly reduce wireless range and video smoothness.

**External antenna (optional):** the Waveshare ESP32-C5-ZERO also has an IPEX (U.FL) connector for an external 5 GHz antenna. The firmware uses the onboard antenna by default. To use an external antenna, connect it to the IPEX connector and connect **GPIO 8** to **GND** with a wire or a jumper; leave GPIO 8 unconnected for the onboard antenna. The choice is read at every power-on. The LILYGO T-Dongle-C5 always uses its own antenna.

| Component | Description | Image |
| :--- | :--- | :---: |
| **Waveshare ESP32-C5-ZERO** | **Required** (unless you use the LILYGO T-Dongle-C5). Compact ESP32-C5 board (4 MB Flash, RISC-V 240 MHz, Wi-Fi 6 5 GHz). | <img src="docs/img/waveshare-esp32-c5-zero.png" width="110" alt="Waveshare ESP32-C5-ZERO"> |
| **0.96" IPS LCD — ST7735 (Optional)** | 160×80 colour TFT display to show the 5 GHz radio channel and paired player (Waveshare only). | <img src="docs/img/IPS_0_96_pollici_TFT_display_LCD_ST7735_80x160.png" width="150" alt="ST7735 0.96 inch Display"> |
| **LILYGO T-Dongle-C5 (Alternative)** | Ready-made USB-A dongle: ESP32-C5 with 16 MB Flash and a built-in 0.96" ST7735 display, in a clear case. | <img src="docs/img/LILYGO-T-Dongle-C5.png" width="150" alt="LILYGO T-Dongle-C5"> |

> [!NOTE]
> **The display is optional but recommended:** it shows the OpenFIRE logo at boot, the selected 5 GHz channel (`CH 36`), and whether the dongle is `FREE` or paired (`P1`–`P4`).

### Pinout and Wiring Diagram

<p align="center">
  <img src="docs/board_scheme/SCOPE_DONGLE-esp32-c5-zero.svg" width="90%" alt="Waveshare ESP32-C5-ZERO Scope Dongle Pinout">
</p>

| Display Pin (ST7735 0.96") | Waveshare ESP32-C5-ZERO Pin | Notes |
| :---: | :---: | :--- |
| **GND** | **GND** | Ground |
| **VCC** | **3V3** | 3.3V power output from the C5-ZERO |
| **SCL** | **GPIO 0** | SPI Clock (`SCLK`) |
| **SDA** | **GPIO 1** | SPI Data (`MOSI`) |
| **RES** | **GPIO 2** | Reset |
| **DC** | **GPIO 3** | Data / Command |
| **CS** | **GPIO 4** | Chip Select |
| **BLK** | **GPIO 5** | Backlight |

### LILYGO T-Dongle-C5 (integrated display)

<p align="center">
  <img src="docs/board_scheme/SCOPE_DONGLE-LILYGO-T-Dongle-C5.svg" width="90%" alt="LILYGO T-Dongle-C5 Scope Dongle">
</p>

* **No wiring:** the 0.96" ST7735 display is already connected on the board (SCLK GPIO 6, MOSI GPIO 2, CS GPIO 10, DC GPIO 3, RST GPIO 1, BLK GPIO 0). Plug the dongle straight into a USB-A port of the PC.
* **RGB LED:** the board's small LED shares the display lines, so it changes colour while the dongle is searching for a channel and while it is `FREE`. This is normal: the firmware turns it off as soon as a Scope pairs (`P1`–`P4`).
* **Flashing:** the board only has a **BOOT** button (no RST): see *Troubleshooting* below.

> [!TIP]
> **Choosing the best USB port on your PC (important for video quality):** the ESP32-C5 uses a built-in USB Serial/JTAG interface whose throughput can vary significantly depending on the PC's USB host controller. If the OpenFIRE Scope Daemon reports a low USB bandwidth (around 140–180 KB/s), try plugging the Scope Dongle into a **different rear USB 3.0 port** (ports connected directly to the CPU controller rather than chipset/front-panel ports, or a good USB hub) — this often doubles or triples the bandwidth (350–400+ KB/s) with a noticeable boost in image sharpness and frame rate.

---

## Firmware Installation and Flashing

The Scope Dongle is programmed through its USB port (**USB-C** on the Waveshare ESP32-C5-ZERO, **USB-A** on the LILYGO T-Dongle-C5).

#### WEB FLASHER (Recommended for all users)
The recommended way to install or update the firmware. Nothing to install: it runs in your browser.
* **Requirements:** a computer with Google Chrome, Microsoft Edge or Opera.

**[LAUNCH OPENFIRE ESP32 WEB FLASHER](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebFlasher/?lang=en)**

In the Web Flasher choose **Scope Dongle** and your board (**Waveshare ESP32-C5-ZERO** or **LILYGO T-Dongle-C5**). Use firmware from the same release as the gun and the scope.

---

#### *FOR ADVANCED USERS:*
If your browser does not support the Web Flasher, or you prefer the command line, you can install the firmware manually.

### Simplified Procedure with Script
The fastest way, with nothing else to install on the computer.

1. Go to the **[Releases](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/releases)** page.
2. Download the "Simplified Procedure" ZIP for the Scope Dongle and your operating system (e.g. `OpenFIRE-SCOPE_DONGLE-WAVESHARE_ESP32_C5_ZERO_N4-windows-64bit.zip` or `OpenFIRE-SCOPE_DONGLE-LILYGO_T_DONGLE_C5-windows-64bit.zip`).
3. Extract the whole ZIP into a folder on your computer.
4. Plug the Scope Dongle into the computer.
5. Run the `flash_firmware` script (`.bat` on Windows, `.sh` on Linux and macOS) and follow the instructions on screen.

### Troubleshooting
* **OpenFIRE Scope Daemon is running (Port Busy):** before flashing or updating any ESP32 board over USB, click **"Suspend (release the ports)"** in the Scope Daemon's tray menu so it closes all serial ports. Click **"Resume"** once flashing is finished.
* **The installation does not start (`Connecting...`):** hold the small **BOOT** button on the Waveshare ESP32-C5-ZERO, press and release **RST** (or plug in the USB cable while holding **BOOT**), and release **BOOT** once flashing starts. On the **LILYGO T-Dongle-C5**, unplug it, hold **BOOT** while plugging it back into the USB port, and release **BOOT** once flashing starts.
* **Antivirus false positive (Windows):** the script uses Espressif's original `esptool.exe`, which some antivirus programs may flag. Download the package from the official Releases page and verify its origin before allowing it; do not disable your antivirus globally.
* **Manual installation:** the single `.bin` file is also on the Releases page, for esptool or graphical tools (address `0x0`).

---

## Boot and Synchronization Sequence (Pairing)

The Scope Dongle needs no buttons and no manual setup: it does everything by itself. When you plug it into the computer:

1. **Channel selection (~6 s):** the dongle listens briefly on the 5 GHz channels (`36, 40, 44, 48`) and picks the one with the least interference (avoiding channels already used by other OpenFIRE Scope Dongles). *With a display, it shows `Searching / best channel / Scanning WiFi` with an animated wave icon while scanning.*
2. **Waiting (`FREE`):** it starts its wireless link and waits for a Scope *(with a display you see `CH xx` and `FREE`)*. While free, the **OpenFIRE Scope Daemon** automatically detects it and measures the USB port bandwidth.
3. **Pairing (`P1`–`P4`):** when you switch on a lightgun equipped with a Scope, the Scope finds the first free Scope Dongle and pairs with it exclusively. The display switches to `P1` (or `P2`–`P4`) and the dongle hides its network so other scopes will not connect to it.
4. **Live video:** the **OpenFIRE Scope Daemon** automatically starts streaming video to the paired player — either directly from a supported game (over local UDP/TCP) or, on Windows, by capturing the game screen around the lightgun's aim point. On Windows, to see a game that does not send its video to the daemon, tick **Screen capture on** in the menu of the daemon's icon, or let the capture start by itself in **Settings > Screen capture**; until then the scope shows `NO SIGNAL`. On Linux and macOS the scope shows only games that send their video to the daemon.
5. **Fast reconnection:** if the Scope enters standby/light sleep with the lightgun, turns off, or walks out of range while the Scope Dongle stays plugged in, the dongle keeps the pairing reserved and resumes video immediately as soon as the Scope comes back.

> [!TIP]
> **Recommended order:** 1) plug in the Scope Dongle(s) and start the **OpenFIRE Scope Daemon** on your PC; 2) switch on your lightgun(s) with Scope. For multiplayer (up to 4 players), plug in one Scope Dongle per Scope.

> [!IMPORTANT]
> **Dongle restart and new pairing**
>
> Every time a Scope Dongle is unplugged and plugged back in, it clears its pairing, chooses the cleanest 5 GHz channel again, and returns to `FREE`. If its Scope is still powered on, it will automatically find the restarted dongle and pair again, unless another free Scope pairs with it first; to pair a Scope with a *different* Scope Dongle, restart both devices.

---
### Questions or Issues?
For technical support and to join the discussion, see the [Community & Support section](../README.md#community-support-english) on the project's home page.

---

<a id="versione-italiana"></a>

[Torna alla Home](../README.md#versione-italiana) / **Scope Dongle Firmware**

<p align="center">
  <a href="#english-version"><img src="../docs/img/gb.png" width="20" alt="English"> English Version</a> &nbsp;•&nbsp; <a href="#versione-italiana"><img src="../docs/img/it.png" width="20" alt="Italiano"> Versione Italiana</a>
</p>

# Scope Dongle Firmware (ESP32-C5)

<p align="center">
  <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/releases"><img src="https://img.shields.io/github/v/release/alessandro-satanassi/OpenFIRE-Firmware-ESP32?include_prereleases&style=flat-square&color=007ec6&label=ultima%20versione" alt="Ultima Versione"></a> <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/tree/main/scope_dongle"><img src="https://img.shields.io/github/languages/top/alessandro-satanassi/OpenFIRE-Firmware-ESP32?style=flat-square&color=success" alt="Linguaggio Principale"></a> <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/tree/main/scope_dongle"><img src="https://img.shields.io/badge/Platform-PlatformIO-orange?style=flat-square&logo=platformio" alt="PlatformIO"></a> <a href="../README.md#community-support-italiano"><img src="https://img.shields.io/badge/Discord-Community-5865F2?style=flat-square&logo=discord&logoColor=white" alt="Discord Community"></a> <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/blob/main/LICENSE"><img src="https://img.shields.io/github/license/alessandro-satanassi/OpenFIRE-Firmware-ESP32?style=flat-square&label=licenza" alt="Licenza"></a>
</p>

<p align="center">
  <img src="docs/img/copertina_scope_dongle.jpg" alt="OpenFIRE Firmware ESP32 Scope Dongle" width="100%">
</p>

---
> **Hardware sponsored by [PCBWay](https://www.pcbway.com)**
---

Lo **Scope Dongle** è il trasmettitore USB senza fili che invia il video dal tuo PC allo **[Scope OpenFIRE](../scope/README.md#versione-italiana)** montato sulla lightgun. Inseriscilo in una porta USB del computer, avvia l'**[OpenFIRE Scope Daemon](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon#versione-italiana)** (da scaricare ed eseguire sul PC: **[https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest)**), accendi la pistola con il mirino e i due si associano automaticamente tramite **Wi-Fi 6 a 5 GHz**.

Ogni Scope Dongle si abbina in modo esclusivo a un singolo Scope e sceglie da solo il canale 5 GHz più libero (`36, 40, 44, 48`), permettendoti di giocare fino a **4 giocatori contemporaneamente** senza interferenze — del tutto separato dalla radio a 2,4 GHz usata dalla lightgun.

## Hardware Supportato e Cablaggio

Lo Scope Dongle si basa sulla piccolissima scheda **Waveshare ESP32-C5-ZERO** (4 MB Flash, Wi-Fi 6 5 GHz). Si collega al PC con un normale cavo USB-C dati, che porta sia l'alimentazione sia il flusso video (nessun driver richiesto su Windows 10/11, Linux o macOS).

Funziona anche sulla **LILYGO T-Dongle-C5** (16 MB Flash, display ST7735 da 0,96" integrato, spina USB-A): nessun cablaggio e nessuna saldatura, basta installare il firmware e inserirla direttamente nel PC (vedi [LILYGO T-Dongle-C5](#lilygo-t-dongle-c5-display-integrato) più sotto).

* **Senza display (nessuna saldatura):** basta installare il firmware sulla Waveshare ESP32-C5-ZERO e collegarla al PC — funziona subito così com'è.
* **Con display opzionale:** puoi collegare un piccolo **display LCD IPS a colori da 0,96 pollici ST7735** per vedere a colpo d'occhio il canale 5 GHz e il giocatore abbinato (`FREE` oppure `P1`–`P4`).

**Antenna:** lascia libera una piccola area intorno all'antenna a 5 GHz della scheda (la piccola antenna ceramica rossa nella parte inferiore della Waveshare ESP32-C5-ZERO). Non far passare fili sopra o a ridosso e non coprirla con metallo: fili a contatto con l'antenna riducono molto la portata e la fluidità del video.

**Antenna esterna (facoltativa):** la Waveshare ESP32-C5-ZERO ha anche un connettore IPEX (U.FL) per un'antenna esterna a 5 GHz. Il firmware usa l'antenna integrata come impostazione predefinita. Per usare un'antenna esterna, collegala al connettore IPEX e collega il **GPIO 8** a **GND** con un filo o un ponticello; lascia il GPIO 8 scollegato per l'antenna integrata. La scelta viene letta a ogni accensione. La LILYGO T-Dongle-C5 usa sempre la propria antenna.

| Componente | Descrizione | Immagine |
| :--- | :--- | :---: |
| **Waveshare ESP32-C5-ZERO** | **Obbligatoria** (se non usi la LILYGO T-Dongle-C5). Scheda ESP32-C5 compatta (4 MB Flash, RISC-V 240 MHz, Wi-Fi 6 5 GHz). | <img src="docs/img/waveshare-esp32-c5-zero.png" width="110" alt="Waveshare ESP32-C5-ZERO"> |
| **Display LCD IPS 0,96" — ST7735 (Opzionale)** | Display TFT a colori 160×80 per visualizzare il canale 5 GHz e il giocatore abbinato (solo Waveshare). | <img src="docs/img/IPS_0_96_pollici_TFT_display_LCD_ST7735_80x160.png" width="150" alt="Display ST7735 0,96 pollici"> |
| **LILYGO T-Dongle-C5 (Alternativa)** | Dongle USB-A già pronto: ESP32-C5 con 16 MB Flash e display ST7735 da 0,96" integrato, in un case trasparente. | <img src="docs/img/LILYGO-T-Dongle-C5.png" width="150" alt="LILYGO T-Dongle-C5"> |

> [!NOTE]
> **Il display è facoltativo ma consigliato:** mostra il logo OpenFIRE all'avvio, il canale 5 GHz scelto (`CH 36`) e se il dongle è libero (`FREE`) o abbinato (`P1`–`P4`).

### Pinout e Schema di Collegamento

<p align="center">
  <img src="docs/board_scheme/SCOPE_DONGLE-esp32-c5-zero.svg" width="90%" alt="Pinout Waveshare ESP32-C5-ZERO Scope Dongle">
</p>

| Pin Display (ST7735 0,96") | Pin Waveshare ESP32-C5-ZERO | Note |
| :---: | :---: | :--- |
| **GND** | **GND** | Massa |
| **VCC** | **3V3** | Alimentazione 3,3V in uscita dalla C5-ZERO |
| **SCL** | **GPIO 0** | Clock SPI (`SCLK`) |
| **SDA** | **GPIO 1** | Dati SPI (`MOSI`) |
| **RES** | **GPIO 2** | Reset |
| **DC** | **GPIO 3** | Data / Command |
| **CS** | **GPIO 4** | Chip Select |
| **BLK** | **GPIO 5** | Retroilluminazione (Backlight) |

### LILYGO T-Dongle-C5 (display integrato)

<p align="center">
  <img src="docs/board_scheme/SCOPE_DONGLE-LILYGO-T-Dongle-C5.svg" width="90%" alt="LILYGO T-Dongle-C5 Scope Dongle">
</p>

* **Nessun cablaggio:** il display ST7735 da 0,96" è già collegato sulla scheda (SCLK GPIO 6, MOSI GPIO 2, CS GPIO 10, DC GPIO 3, RST GPIO 1, BLK GPIO 0). Inserisci il dongle direttamente in una porta USB-A del PC.
* **LED RGB:** il piccolo LED della scheda condivide le linee del display, quindi cambia colore mentre il dongle cerca il canale e mentre è `FREE`. È normale: il firmware lo spegne appena uno Scope si abbina (`P1`–`P4`).
* **Flashing:** la scheda ha solo il pulsante **BOOT** (niente RST): vedi *Risoluzione dei Problemi* più sotto.

> [!TIP]
> **Scegliere la porta USB migliore sul PC (importante per la qualità video):** l'ESP32-C5 usa un'interfaccia USB Serial/JTAG integrata la cui velocità effettiva può variare molto a seconda del controller USB del computer. Se l'OpenFIRE Scope Daemon segnala una banda USB bassa (intorno a 140–180 KB/s), prova a collegare lo Scope Dongle a **un'altra porta USB 3.0 posteriore** (le porte gestite direttamente dal controller della CPU anziché quelle del chipset/pannello frontale, oppure un buon hub USB): spesso la banda raddoppia o triplica (350–400+ KB/s) migliorando subito nitidezza e fluidità.

---

## Installazione e Flashing del Firmware

Lo Scope Dongle si programma tramite la sua porta USB (**USB-C** sulla Waveshare ESP32-C5-ZERO, **USB-A** sulla LILYGO T-Dongle-C5).

#### WEB FLASHER (Consigliato per qualsiasi utente)
Il modo consigliato per installare o aggiornare il firmware. Niente da installare: funziona nel browser.
* **Requisiti:** un computer con Google Chrome, Microsoft Edge o Opera.

**[AVVIA OPENFIRE ESP32 WEB FLASHER](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebFlasher/?lang=it)**

Nel Web Flasher scegli **Scope Dongle** e la tua scheda (**Waveshare ESP32-C5-ZERO** oppure **LILYGO T-Dongle-C5**). Usa firmware della stessa release della pistola e dello scope.

---

#### *PER UTENTI ESPERTI:*
Se il tuo browser non supporta il Web Flasher, o preferisci la riga di comando, puoi installare manualmente il firmware.

### Procedura Semplificata con Script
Il metodo più veloce, senza nient'altro da installare sul computer.

1. Vai alla pagina delle **[Releases](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/releases)**.
2. Scarica lo ZIP "Procedura Semplificata" per lo Scope Dongle e il tuo sistema operativo (es. `OpenFIRE-SCOPE_DONGLE-WAVESHARE_ESP32_C5_ZERO_N4-windows-64bit.zip` oppure `OpenFIRE-SCOPE_DONGLE-LILYGO_T_DONGLE_C5-windows-64bit.zip`).
3. Estrai tutto lo ZIP in una cartella del computer.
4. Inserisci lo Scope Dongle nel computer.
5. Esegui lo script `flash_firmware` (`.bat` su Windows, `.sh` su Linux e macOS) e segui le istruzioni a schermo.

### Risoluzione dei Problemi
* **OpenFIRE Scope Daemon attivo (porta occupata):** prima di programmare o aggiornare qualsiasi scheda ESP32 via USB, scegli **"Sospendi (rilascia le porte)"** nel menu dell'icona dello Scope Daemon, così chiude tutte le porte seriali. Al termine clicca **"Riprendi"**.
* **L'installazione non parte (`Connecting...`):** tieni premuto il piccolo pulsante **BOOT** sulla Waveshare ESP32-C5-ZERO, premi e rilascia **RST** (oppure inserisci il cavo USB tenendo premuto **BOOT**) e rilascia **BOOT** appena parte la scrittura. Sulla **LILYGO T-Dongle-C5** scollegala, tieni premuto **BOOT** mentre la reinserisci nella porta USB e rilascia **BOOT** appena parte la scrittura.
* **Falso positivo dell'antivirus (Windows):** lo script usa l'`esptool.exe` originale di Espressif, che alcuni antivirus possono segnalare. Scarica il pacchetto dalla pagina Releases ufficiale e verificane la provenienza prima di consentirne l'esecuzione; non disattivare l'antivirus globalmente.
* **Installazione manuale:** nella pagina Releases è disponibile anche il singolo file `.bin`, per esptool o programmi grafici (indirizzo `0x0`).

---

## Sequenza di Avvio e Sincronizzazione (Pairing)

Lo Scope Dongle non richiede pulsanti né configurazioni: fa tutto da solo. Quando lo inserisci nel computer:

1. **Scelta del canale (~6 s):** il dongle ascolta brevemente i canali a 5 GHz (`36, 40, 44, 48`) e sceglie quello con meno interferenze (evitando i canali già occupati da altri Scope Dongle OpenFIRE). *Con il display vedi `Searching / best channel / Scanning WiFi` con un'animazione a onde durante la scansione.*
2. **Attesa (`FREE`):** avvia il collegamento wireless e resta in attesa di uno Scope *(con display vedi `CH xx` e `FREE`)*. Mentre è libero, l'**OpenFIRE Scope Daemon** lo rileva automaticamente e misura la banda della porta USB.
3. **Associazione (`P1`–`P4`):** quando accendi una lightgun dotata di Scope, questa trova il primo Scope Dongle libero e si abbina in modo esclusivo. Sul display compare `P1` (o `P2`–`P4`) e il dongle nasconde la propria rete così gli altri mirini non si collegano a lui.
4. **Video dal vivo:** l'**OpenFIRE Scope Daemon** avvia automaticamente lo streaming video verso il giocatore abbinato — direttamente dal gioco (via UDP/TCP locale) oppure, su Windows, catturando lo schermo attorno al punto di mira della lightgun. Su Windows, per vedere un gioco che non manda il suo video al demone, spunta **Cattura dello schermo attiva** nel menu dell'icona del demone, oppure fai partire la cattura da sola in **Impostazioni > Cattura dello schermo**; fino ad allora il mirino mostra `NO SIGNAL`. Su Linux e macOS il mirino mostra solo i giochi che mandano il loro video al demone.
5. **Riconnessione rapida:** se lo Scope entra in standby/light sleep insieme alla lightgun, viene spento o esce dalla portata radio lasciando lo Scope Dongle inserito, questo mantiene l'abbinamento riservato e riprende subito il video appena lo Scope torna online.

> [!TIP]
> **Ordine di accensione consigliato:** 1) inserisci lo/gli Scope Dongle nel PC e avvia l'**OpenFIRE Scope Daemon**; 2) accendi la/le lightgun con Scope. In multiplayer (fino a 4 giocatori), inserisci uno Scope Dongle per ogni Scope.

> [!IMPORTANT]
> **Riavvio del dongle e nuova associazione**
>
> Ogni volta che lo Scope Dongle viene scollegato e ricollegato, azzera l'abbinamento, sceglie di nuovo il canale 5 GHz migliore e torna `FREE`. Se il suo Scope è ancora acceso, ritroverà automaticamente il dongle riavviato e si riabbinerà, a meno che un altro Scope libero non si abbini prima; per associare uno Scope a uno Scope Dongle *diverso*, riavvia entrambi i dispositivi.

---
### Domande o Problemi?
Per supporto tecnico e per unirti alla community, consulta la [sezione Community e Supporto](../README.md#community-support-italiano) nella Home del progetto.
