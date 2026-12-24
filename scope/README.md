<a id="english-version"></a>

[Back to Home](../README.md#english-version) / **Scope Firmware**

<p align="center">
  <a href="#english-version"><img src="../docs/img/gb.png" width="20" alt="English"> English Version</a> &nbsp;•&nbsp; <a href="#versione-italiana"><img src="../docs/img/it.png" width="20" alt="Italiano"> Versione Italiana</a>
</p>

# Scope Firmware (ESP32-C5)

<p align="center">
  <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/releases"><img src="https://img.shields.io/github/v/release/alessandro-satanassi/OpenFIRE-Firmware-ESP32?include_prereleases&style=flat-square&color=007ec6&label=latest%20version" alt="Latest Version"></a> <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/tree/main/scope"><img src="https://img.shields.io/github/languages/top/alessandro-satanassi/OpenFIRE-Firmware-ESP32?style=flat-square&color=success" alt="Top Language"></a> <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/tree/main/scope"><img src="https://img.shields.io/badge/Platform-PlatformIO-orange?style=flat-square&logo=platformio" alt="PlatformIO"></a> <a href="../README.md#community-support-english"><img src="https://img.shields.io/badge/Discord-Community-5865F2?style=flat-square&logo=discord&logoColor=white" alt="Discord Community"></a> <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/blob/main/LICENSE"><img src="https://img.shields.io/github/license/alessandro-satanassi/OpenFIRE-Firmware-ESP32?style=flat-square" alt="License"></a>
</p>

<p align="center">
  <img src="docs/img/copertina_scope.jpg" alt="OpenFIRE Firmware ESP32 Scope" width="100%">
</p>

---
> **Hardware sponsored by [PCBWay](https://www.pcbway.com)**
---

The **Scope** is the electronic sniper sight mounted directly on top of your OpenFIRE lightgun. It shows a live zoomed-in view of what you are aiming at (like *Silent Scope* and similar arcade games) on a crisp **1.28-inch round colour display**, up to 60 frames per second, completely wirelessly over **Wi-Fi 6 at 5 GHz**.

Inside the gun, the Scope connects to the lightgun's ESP32-S3 with just a few wires: it automatically learns which player you are (`P1`–`P4`), follows the **battery standby (light sleep)** of the gun, and receives the gun's tilt (roll) angle so the image inside the scope **rotates in real time to keep the horizon level** when you tilt the lightgun.

> [!IMPORTANT]
> **To use the scope you need a program on the PC: the [OpenFIRE Scope Daemon](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon).** It is free, and it sends the game video to the scope through the **[Scope Dongle](../scope_dongle/README.md)** plugged into the computer. While it is not running, the scope shows no video. You need one Scope Dongle per scope, up to 4 players.

## Quick Start

**Only the first time**

1. **Prepare the scope:** build it (its body can be [printed in 3D](#3d-printed-enclosure-openfire-scope-3d)), connect it to the gun ([wiring](#pinout-and-wiring-diagram)) and assign the two **Scope UART** pins in the WebApp ([how to](../lightgun/src/README.md#video-scope)).
2. **Install the firmware** on the Scope ([how to](#firmware-installation-and-flashing)) and on the Scope Dongle ([how to](../scope_dongle/README.md#firmware-installation-and-flashing)). Use the same release as the gun.
3. **Download the OpenFIRE Scope Daemon** for your system: **[https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest)**. On Windows either of the two ZIP files is fine: extract the whole ZIP into a folder. On Linux see [serial port permissions](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon#linux-serial-port-permissions), on macOS see [first start](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon#macos-first-start).

**Every time you play, in this order**

1. **Plug the Scope Dongle** into the computer.
2. **Start the OpenFIRE Scope Daemon** and leave it running while you play. On Windows double-click `OpenFIRE-Scope-Daemon.exe` in the folder you extracted. Its icon appears in the notification area, next to the clock (in the menu bar on macOS).
3. **Switch on the gun with its scope.** After a few seconds the scope pairs by itself and shows your player in green, for example `P1`.
4. **Start the game.** For the first try, [Sniper Protocol](#try-it-with-sniper-protocol) is made for the scope. If the game sends its video to the daemon, the scope shows it straight away. Otherwise, on Windows, open the menu of the daemon's icon and tick **Screen capture on**. On Linux and macOS the scope shows only games that send their video to the daemon.

**If something is missing**

* **The scope stays on `SEARCH P1`:** it does not find a free Scope Dongle. Check that the dongle is plugged in and that you have one for each scope.
* **The scope shows `NO SIGNAL`:** it is paired, but no video arrives from the PC. Check that the daemon is running and, on Windows, that **Screen capture on** is ticked.

> [!TIP]
> To skip steps 2 and 4 in the future, open the settings of the daemon: **Settings > Advanced > Start at login** starts it with the computer, and **Settings > Screen capture** (Windows) can start the capture by itself.

## Try It with Sniper Protocol

<p align="center">
  <a href="https://github.com/alessandro-satanassi/OpenFIRE-SniperProtocol#english"><img src="docs/img/sniper_protocol.webp" width="640" alt="OpenFIRE – Sniper Protocol: some moments of the game, with the scope view at the bottom right"></a><br>
  <em>The round view at the bottom right is what you see in the scope on the gun.</em>
</p>

**[OpenFIRE – Sniper Protocol](https://github.com/alessandro-satanassi/OpenFIRE-SniperProtocol#english)** is a free arcade shooter made for the OpenFIRE scope. Find the right window on the screen, then look through the scope to tell the attacker from the hostage.

1. **Download the game** for Windows, Linux or macOS from the **[latest release](https://github.com/alessandro-satanassi/OpenFIRE-SniperProtocol/releases/latest)** and extract the ZIP.
2. Get everything ready as in the [Quick Start](#quick-start): Scope Dongle plugged in, daemon running, gun on. The gun must be player 1: the scope shows `P1` in green.
3. **Start OpenFIRE-SniperProtocol**, choose **Easy** and press **Play**. The scope shows the game by itself: there is no screen capture to turn on. On macOS, if the first start is blocked: System Settings > Privacy & Security > **Open Anyway**.

Recoil, rumble, LEDs and the ammo display of the gun follow the game too, without installing MAMEHOOKER. No scope yet? Play with the gun alone or with just a mouse: the scope appears on the monitor.

## Supported Hardware and Wiring

To build the Scope you need only two components:

| Component | Description | Image |
| :--- | :--- | :---: |
| **Waveshare ESP32-C5-ZERO** | **Required.** Compact ESP32-C5 board (4 MB Flash, 240 MHz RISC-V, Wi-Fi 6 5 GHz). | <img src="docs/img/waveshare-esp32-c5-zero.png" width="110" alt="Waveshare ESP32-C5-ZERO"> |
| **1.28" Round IPS LCD — GC9A01** | **Required.** 240×240 round colour TFT display (SPI, 3.3V logic). Commonly sold in two PCB formats: **8-pin** (with `BLK` pin) or **7-pin** compact round tab (without `BLK` pin) — **both are fully supported**. | <img src="docs/img/GC9A01_1_28_round_display_240x240.jpg" width="140" alt="GC9A01 1.28 inch Round Display 8-pin"><br><img src="docs/img/GC9A01_1_28_round_display_7pin.jpg" width="170" alt="GC9A01 1.28 inch Round Display 7-pin"> |

**Antenna:** keep a small clear area around the board's 5 GHz antenna (the small red ceramic antenna at the bottom of the Waveshare ESP32-C5-ZERO). Do not route wires over it or right next to it, and do not enclose it in metal: wires touching the antenna greatly reduce wireless range and video smoothness.

**External antenna (optional):** the Waveshare ESP32-C5-ZERO also has an IPEX (U.FL) connector for an external 5 GHz antenna. The firmware uses the onboard antenna by default. To use an external antenna, connect it to the IPEX connector and connect **GPIO 8** to **GND** with a wire or a jumper; leave GPIO 8 unconnected for the onboard antenna. The choice is read at every power-on.

### Pinout and Wiring Diagram

<p align="center">
  <img src="docs/board_scheme/SCOPE-esp32-c5-zero.svg" width="90%" alt="Waveshare ESP32-C5-ZERO Scope Pinout">
</p>

#### 1. Round Display Connection (GC9A01 1.28" 240×240)

| Display Pin | Waveshare ESP32-C5-ZERO Pin | Notes |
| :---: | :---: | :--- |
| **GND** | **GND** | Common ground |
| **VCC** | **3V3** | 3.3V power output from the C5-ZERO |
| **BLK** *(8-pin only)* | **GPIO 0** | Backlight *(skip on 7-pin modules without `BLK`)* |
| **SCL** | **GPIO 1** | SPI Clock (`SCLK`) |
| **SDA** | **GPIO 2** | SPI Data (`MOSI`) |
| **RES** / **RST** | **GPIO 3** | Reset |
| **DC** | **GPIO 4** | Data / Command |
| **CS** | **GPIO 5** | Chip Select |

#### 2. Connection to the Lightgun (ESP32-S3)

The Scope communicates with the lightgun's ESP32-S3 over a simple serial link (UART, 3.3V logic) to receive the player number, the gun's roll angle, display on/off, and standby/wake commands:

| Waveshare ESP32-C5-ZERO (Scope) | Lightgun (ESP32-S3) | Notes |
| :---: | :---: | :--- |
| **GPIO 10** (`UART TX`) | **Scope UART RX** | Cross TX → RX |
| **GPIO 9** (`UART RX`) | **Scope UART TX** | Cross RX ← TX |
| **GND** | **GND** | Common ground (required!) |
| **5V** | **5V** | Power from the lightgun's 5V rail (or battery regulator) |

> [!IMPORTANT]
> **Remember to cross TX and RX** (Scope `GPIO 10` goes to Lightgun `RX`; Scope `GPIO 9` goes to Lightgun `TX`) and always connect **GND** between the two boards. On the Lightgun side, assign the two free pins you chose for `Scope UART TX` and `Scope UART RX` in the [OpenFIRE WebApp](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebApp/?lang=en).

### 3D-Printed Enclosure (OpenFIRE-Scope-3D)

<p align="center">
  <a href="https://github.com/alessandro-satanassi/OpenFIRE-Scope-3D#-english"><img src="docs/img/scope_3d_360.webp" width="480" alt="OpenFIRE-Scope-3D: the printed scope seen from all sides"></a><br>
  <em>Real photos of a printed and assembled scope.</em>
</p>

If you do not want to design your own case, **[OpenFIRE-Scope-3D](https://github.com/alessandro-satanassi/OpenFIRE-Scope-3D#-english)** is a ready-to-print scope enclosure for this build, with a Picatinny rail mount: plates ready to slice (3MF), STL files, the FreeCAD project to customise it, and a step-by-step printing and assembly guide. Besides the two components above it needs:
* a **SS12D00G3** micro slide switch, to switch the scope on and off;
* a **4-pin magnetic pogo-pin connector** (optional), for the four wires to the gun;
* **M3** screws, nuts and heat-set inserts (full list in the project).

The display seat is sized for the **7-pin GC9A01** module with straight male header. You are free to modify the enclosure or build your own.

---

## Firmware Installation and Flashing

The Scope is programmed through its own **USB-C** port. Before flashing, disconnect the Scope's `5V` wire from the lightgun (or make sure the lightgun is switched off) so the board is powered only by the PC's USB cable.

#### WEB FLASHER (Recommended for all users)
The recommended way to install or update the firmware. Nothing to install: it runs in your browser.
* **Requirements:** a computer with Google Chrome, Microsoft Edge or Opera.

**[LAUNCH OPENFIRE ESP32 WEB FLASHER](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebFlasher/?lang=en)**

In the Web Flasher choose **Scope** and the **Waveshare ESP32-C5-ZERO** board. Use firmware from the same release as the gun.

---

#### *FOR ADVANCED USERS:*
If your browser does not support the Web Flasher, or you prefer the command line, you can install the firmware manually.

### Simplified Procedure with Script
The fastest way, with nothing else to install on the computer.

1. Go to the **[Releases](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/releases)** page.
2. Download the "Simplified Procedure" ZIP for the Scope and your operating system (e.g. `OpenFIRE-SCOPE-WAVESHARE_ESP32_C5_ZERO_N4-windows-64bit.zip`).
3. Extract the whole ZIP into a folder on your computer.
4. Connect the Scope's **USB-C** port to the computer.
5. Run the `flash_firmware` script (`.bat` on Windows, `.sh` on Linux and macOS) and follow the instructions on screen.

### Troubleshooting
* **The installation does not start (`Connecting...`):** hold the small **BOOT** button on the Waveshare ESP32-C5-ZERO, press and release **RST** (or plug in the USB cable while holding **BOOT**), and release **BOOT** once flashing starts.
* **OpenFIRE Scope Daemon is running:** before flashing any ESP32-C5 board via USB, click **"Suspend (release the ports)"** in the Scope Daemon's tray menu so it does not grab the serial port during flashing.
* **Antivirus false positive (Windows):** the script uses Espressif's original `esptool.exe`, which some antivirus programs may flag. Download the package from the official Releases page and verify its origin before allowing it; do not disable your antivirus globally.
* **Manual installation:** the single `.bin` file is also on the Releases page, for esptool or graphical tools (address `0x0`).

---

## Boot, Pairing and On-Screen Indicators

The Scope needs no buttons and no manual Wi-Fi setup: it handles everything automatically. When you power on the lightgun:

1. **Logo and `WAIT`:** the OpenFIRE logo appears on the round display. The Scope waits a moment for the lightgun's ESP32-S3 to tell it which player number it is (`P1`–`P4`).
2. **Searching (`SEARCH P1` + spinning logo):** as soon as the player number arrives, the logo starts spinning and the Scope scans the 5 GHz channels (`36, 40, 44, 48`) looking for a free **Scope Dongle** (or the Scope Dongle it was already paired with).
3. **Paired (`P1 CH 36`):** the logo stops upright and the screen shows your player number and the 5 GHz channel in green.
4. **Live Video / `NO SIGNAL`:**
   * As soon as the PC daemon sends video (from a supported game or Windows screen capture), the round display switches straight to the live scope view and automatically counter-rotates with the gun's roll.
   * When the game is paused, the scope freezes cleanly on the last image.
   * If no video is being sent by the PC, the screen shows the OpenFIRE logo with **`NO SIGNAL`** in red. On Windows, to see a game that does not send its video to the daemon, tick **Screen capture on** in the menu of the daemon's icon, or let the capture start by itself in **Settings > Screen capture**; until then the scope shows `NO SIGNAL`. On Linux and macOS the scope shows only games that send their video to the daemon.
   * **Automatic standby (power saving):** when your battery-powered lightgun enters standby, the Scope automatically shuts down its display and Wi-Fi radio and enters low-power light sleep. Pulling the lightgun's trigger wakes both devices up and reconnects straight to the same Scope Dongle.
5. **Diagnostic codes (yellow, above the logo):** while the Scope is searching, a short yellow code may appear above the logo. Nothing appears after a normal power-on. The codes stay until the Scope is switched off, so you can read them after a dropout:
   * **`R<n>`** — the Scope restarted by itself: `R4` crash, `R5`/`R6`/`R7` watchdog, `R9` supply voltage too low (brownout: check battery, cables and power), `R14` power glitch, `R15` CPU lockup.
   * **`D<n>`** — Wi-Fi reason of the last lost link: `D200` signal lost (beacon timeout: distance, obstacles, interference or antenna), `D4` link idle too long, `D2`/`D3`/`D6`/`D7` disconnected by the Scope Dongle (for example after it was unplugged or restarted).
   * Other numbers: `R` follows ESP-IDF `esp_reset_reason()`, `D` the ESP-IDF Wi-Fi disconnection reasons.
   * Please include the code when you report a problem.

> [!TIP]
> **Recommended startup order:** 1) plug the **Scope Dongle** into the PC and start the **OpenFIRE Scope Daemon**; 2) switch on your lightgun (and Scope). With multiple players (up to 4), use one Scope Dongle per Scope: each pair automatically locks onto its own 5 GHz channel.

> [!IMPORTANT]
> **Fixed pairing until restart**
>
> Once a Scope and a Scope Dongle pair, they stay locked exclusively to each other until restarted. If the wireless signal drops briefly — or if you restart the Scope with the same player number — it reconnects automatically to the exact same Scope Dongle without stealing another player's dongle. If the Scope comes back with a different player number, its old Scope Dongle refuses it and stays reserved, and the Scope pairs with a free Scope Dongle. To pair a Scope with a different Scope Dongle, restart both devices.

### Acknowledgements
Thanks to **mccutheon** (Discord) of the OpenFIRE Team for the idea of a video scope and for the enthusiasm that started this project.

---
### Questions or Issues?
For technical support and to join the discussion, see the [Community & Support section](../README.md#community-support-english) on the project's home page.

---

<a id="versione-italiana"></a>

[Torna alla Home](../README.md#versione-italiana) / **Scope Firmware**

<p align="center">
  <a href="#english-version"><img src="../docs/img/gb.png" width="20" alt="English"> English Version</a> &nbsp;•&nbsp; <a href="#versione-italiana"><img src="../docs/img/it.png" width="20" alt="Italiano"> Versione Italiana</a>
</p>

# Scope Firmware (ESP32-C5)

<p align="center">
  <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/releases"><img src="https://img.shields.io/github/v/release/alessandro-satanassi/OpenFIRE-Firmware-ESP32?include_prereleases&style=flat-square&color=007ec6&label=ultima%20versione" alt="Ultima Versione"></a> <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/tree/main/scope"><img src="https://img.shields.io/github/languages/top/alessandro-satanassi/OpenFIRE-Firmware-ESP32?style=flat-square&color=success" alt="Linguaggio Principale"></a> <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/tree/main/scope"><img src="https://img.shields.io/badge/Platform-PlatformIO-orange?style=flat-square&logo=platformio" alt="PlatformIO"></a> <a href="../README.md#community-support-italiano"><img src="https://img.shields.io/badge/Discord-Community-5865F2?style=flat-square&logo=discord&logoColor=white" alt="Discord Community"></a> <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/blob/main/LICENSE"><img src="https://img.shields.io/github/license/alessandro-satanassi/OpenFIRE-Firmware-ESP32?style=flat-square&label=licenza" alt="Licenza"></a>
</p>

<p align="center">
  <img src="docs/img/copertina_scope.jpg" alt="OpenFIRE Firmware ESP32 Scope" width="100%">
</p>

---
> **Hardware sponsored by [PCBWay](https://www.pcbway.com)**
---

Lo **Scope** è il mirino elettronico da montare direttamente sopra la tua lightgun OpenFIRE. Mostra in tempo reale la vista ingrandita del punto che stai mirando (come in *Silent Scope* e giochi arcade simili) su un nitido **display rotondo a colori da 1,28 pollici**, fino a 60 fotogrammi al secondo, completamente senza fili via **Wi-Fi 6 a 5 GHz**.

All'interno della pistola, lo Scope si collega all'ESP32-S3 della lightgun con pochi fili: riceve automaticamente il numero del giocatore (`P1`–`P4`), segue lo **standby a batteria (light sleep)** della pistola e legge l'inclinazione (roll) della lightgun così da **ruotare l'immagine nel mirino in tempo reale mantenendo l'orizzonte sempre in piano**.

> [!IMPORTANT]
> **Per usare il mirino serve un programma sul PC: l'[OpenFIRE Scope Daemon](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon#versione-italiana).** È gratuito, e manda il video del gioco al mirino tramite lo **[Scope Dongle](../scope_dongle/README.md#versione-italiana)** inserito nel computer. Finché non è avviato, il mirino non mostra il video. Serve uno Scope Dongle per ogni mirino, fino a 4 giocatori.

## Avvio Rapido

**Solo la prima volta**

1. **Prepara il mirino:** costruiscilo (il corpo si può [stampare in 3D](#custodia-stampabile-in-3d-openfire-scope-3d)), collegalo alla pistola ([collegamenti](#pinout-e-schema-di-collegamento)) e assegna i due pin **UART SCOPE** nella WebApp ([come fare](../lightgun/src/README.md#mirino-video)).
2. **Installa il firmware** sullo Scope ([come fare](#installazione-e-flashing-del-firmware)) e sullo Scope Dongle ([come fare](../scope_dongle/README.md#installazione-e-flashing-del-firmware)). Usa la stessa release della pistola.
3. **Scarica l'OpenFIRE Scope Daemon** per il tuo sistema: **[https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest)**. Su Windows va bene uno qualsiasi dei due file ZIP: estrai tutto lo ZIP in una cartella. Su Linux vedi [permessi delle porte seriali](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon#linux-permessi-delle-porte-seriali), su macOS vedi [primo avvio](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon#macos-primo-avvio).

**Ogni volta che giochi, in quest'ordine**

1. **Inserisci lo Scope Dongle** nel computer.
2. **Avvia l'OpenFIRE Scope Daemon** e lascialo aperto mentre giochi. Su Windows fai doppio clic su `OpenFIRE-Scope-Daemon.exe` nella cartella che hai estratto. La sua icona compare nell'area di notifica, vicino all'orologio (nella barra dei menu su macOS).
3. **Accendi la pistola con il suo mirino.** Dopo qualche secondo il mirino si abbina da solo e mostra in verde il tuo giocatore, per esempio `P1`.
4. **Avvia il gioco.** Per la prima prova c'è [Sniper Protocol](#provalo-con-sniper-protocol), fatto apposta per il mirino. Se il gioco manda il suo video al demone, il mirino lo mostra subito. Altrimenti, su Windows, apri il menu dell'icona del demone e spunta **Cattura dello schermo attiva**. Su Linux e macOS il mirino mostra solo i giochi che mandano il loro video al demone.

**Se manca qualcosa**

* **Il mirino resta su `SEARCH P1`:** non trova uno Scope Dongle libero. Controlla che il dongle sia inserito e di averne uno per ogni mirino.
* **Il mirino mostra `NO SIGNAL`:** è abbinato, ma dal PC non arriva il video. Controlla che il demone sia avviato e, su Windows, che **Cattura dello schermo attiva** sia spuntata.

> [!TIP]
> Per saltare in futuro i passi 2 e 4, apri le impostazioni del demone: **Impostazioni > Avanzate > Avvia all'accesso** lo avvia insieme al computer, e **Impostazioni > Cattura dello schermo** (Windows) può far partire la cattura da sola.

## Provalo con Sniper Protocol

<p align="center">
  <a href="https://github.com/alessandro-satanassi/OpenFIRE-SniperProtocol#italiano"><img src="docs/img/sniper_protocol.webp" width="640" alt="OpenFIRE – Sniper Protocol: alcuni momenti del gioco, con la vista del mirino in basso a destra"></a><br>
  <em>La vista rotonda in basso a destra è quella che vedi nel mirino sulla pistola.</em>
</p>

**[OpenFIRE – Sniper Protocol](https://github.com/alessandro-satanassi/OpenFIRE-SniperProtocol#italiano)** è uno sparatutto arcade gratuito, fatto apposta per il mirino OpenFIRE. Cerca la finestra giusta sullo schermo, poi guarda nel mirino per distinguere l'aggressore dall'ostaggio.

1. **Scarica il gioco** per Windows, Linux o macOS dall'**[ultima release](https://github.com/alessandro-satanassi/OpenFIRE-SniperProtocol/releases/latest)** ed estrai lo ZIP.
2. Prepara tutto come nell'[Avvio rapido](#avvio-rapido): Scope Dongle inserito, demone avviato, pistola accesa. La pistola deve essere il giocatore 1: il mirino mostra `P1` in verde.
3. **Avvia OpenFIRE-SniperProtocol**, scegli **Facile** e premi **Gioca**. Il mirino mostra il gioco da solo: non c'è nessuna cattura dello schermo da attivare. Su macOS, se il primo avvio viene bloccato: Impostazioni di Sistema > Privacy e sicurezza > **Apri comunque**.

Anche rinculo, vibrazione, LED e munizioni sul display della pistola seguono il gioco, senza installare MAMEHOOKER. Non hai ancora il mirino? Gioca con la sola pistola o con il solo mouse: il mirino compare sul monitor.

## Hardware Supportato e Cablaggio

Per autocostruire lo Scope ti servono solo due componenti:

| Componente | Descrizione | Immagine |
| :--- | :--- | :---: |
| **Waveshare ESP32-C5-ZERO** | **Obbligatoria.** Scheda ESP32-C5 compatta (4 MB Flash, RISC-V 240 MHz, Wi-Fi 6 5 GHz). | <img src="docs/img/waveshare-esp32-c5-zero.png" width="110" alt="Waveshare ESP32-C5-ZERO"> |
| **Display LCD IPS Rotondo 1,28" — GC9A01** | **Obbligatorio.** Display TFT rotondo a colori 240×240 (SPI, logica 3,3V). Si trova comunemente in due formati PCB: **8 pin** (con pin `BLK`) oppure **7 pin** compatto con linguetta inferiore (senza pin `BLK`) — **entrambi sono pienamente supportati**. | <img src="docs/img/GC9A01_1_28_round_display_240x240.jpg" width="140" alt="Display rotondo GC9A01 1,28 pollici 8 pin"><br><img src="docs/img/GC9A01_1_28_round_display_7pin.jpg" width="170" alt="Display rotondo GC9A01 1,28 pollici 7 pin"> |

**Antenna:** lascia libera una piccola area intorno all'antenna a 5 GHz della scheda (la piccola antenna ceramica rossa nella parte inferiore della Waveshare ESP32-C5-ZERO). Non far passare fili sopra o a ridosso e non racchiuderla nel metallo: fili a contatto con l'antenna riducono molto la portata e la fluidità del video.

**Antenna esterna (facoltativa):** la Waveshare ESP32-C5-ZERO ha anche un connettore IPEX (U.FL) per un'antenna esterna a 5 GHz. Il firmware usa l'antenna integrata come impostazione predefinita. Per usare un'antenna esterna, collegala al connettore IPEX e collega il **GPIO 8** a **GND** con un filo o un ponticello; lascia il GPIO 8 scollegato per l'antenna integrata. La scelta viene letta a ogni accensione.

### Pinout e Schema di Collegamento

<p align="center">
  <img src="docs/board_scheme/SCOPE-esp32-c5-zero.svg" width="90%" alt="Pinout Waveshare ESP32-C5-ZERO Scope">
</p>

#### 1. Collegamento del Display Rotondo (GC9A01 1,28" 240×240)

| Pin Display | Pin Waveshare ESP32-C5-ZERO | Note |
| :---: | :---: | :--- |
| **GND** | **GND** | Massa comune |
| **VCC** | **3V3** | Alimentazione 3,3V in uscita dalla C5-ZERO |
| **BLK** *(solo 8 pin)* | **GPIO 0** | Retroilluminazione *(non collegare sui moduli a 7 pin senza `BLK`)* |
| **SCL** | **GPIO 1** | Clock SPI (`SCLK`) |
| **SDA** | **GPIO 2** | Dati SPI (`MOSI`) |
| **RES** / **RST** | **GPIO 3** | Reset |
| **DC** | **GPIO 4** | Data / Command |
| **CS** | **GPIO 5** | Chip Select |

#### 2. Collegamento alla Lightgun (ESP32-S3)

Lo Scope dialoga con l'ESP32-S3 della lightgun tramite una semplice seriale (UART, logica 3,3V) per ricevere numero giocatore, angolo di inclinazione (roll), accensione/spegnimento del display e comandi di standby/risveglio:

| Waveshare ESP32-C5-ZERO (Scope) | Lightgun (ESP32-S3) | Note |
| :---: | :---: | :--- |
| **GPIO 10** (`UART TX`) | **UART RX SCOPE** | Incrociare TX → RX |
| **GPIO 9** (`UART RX`) | **UART TX SCOPE** | Incrociare RX ← TX |
| **GND** | **GND** | Massa comune (obbligatoria!) |
| **5V** | **5V** | Alimentazione dalla linea 5V della lightgun (o regolatore batteria) |

> [!IMPORTANT]
> **Ricorda di incrociare TX e RX** (`GPIO 10` dello Scope va su `RX` della Lightgun; `GPIO 9` dello Scope va su `TX` della Lightgun) e collega sempre il **GND** tra le due schede. Lato Lightgun, imposta i due pin liberi che hai scelto per `UART TX SCOPE` e `UART RX SCOPE` tramite la [WebApp OpenFIRE](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebApp/?lang=it).

### Custodia stampabile in 3D (OpenFIRE-Scope-3D)

<p align="center">
  <a href="https://github.com/alessandro-satanassi/OpenFIRE-Scope-3D#-italiano"><img src="docs/img/scope_3d_360.webp" width="480" alt="OpenFIRE-Scope-3D: il mirino stampato visto da tutti i lati"></a><br>
  <em>Foto reali di un mirino stampato e montato.</em>
</p>

Se non vuoi progettare una custodia tua, **[OpenFIRE-Scope-3D](https://github.com/alessandro-satanassi/OpenFIRE-Scope-3D#-italiano)** è una custodia per il mirino pronta da stampare, con attacco per slitta Picatinny: piatti pronti per lo slicer (3MF), file STL, il progetto FreeCAD per personalizzarla e una guida passo passo di stampa e montaggio. Oltre ai due componenti qui sopra servono:
* un microinterruttore a slitta **SS12D00G3**, per accendere e spegnere il mirino;
* un **connettore magnetico pogo a 4 pin** (facoltativo), per i quattro fili verso la pistola;
* viti, dadi e inserti a caldo **M3** (elenco completo nel progetto).

La sede del display è pensata per il modulo **GC9A01 a 7 pin** con pin maschi dritti. Sei libero di modificare la custodia o di costruirne una tua.

---

## Installazione e Flashing del Firmware

Lo Scope si programma tramite la propria porta **USB-C**. Prima di programmarlo, scollega il filo `5V` dalla lightgun (oppure assicurati che la lightgun sia spenta) in modo che la scheda sia alimentata solo dal cavo USB del PC.

#### WEB FLASHER (Consigliato per qualsiasi utente)
Il modo consigliato per installare o aggiornare il firmware. Niente da installare: funziona nel browser.
* **Requisiti:** un computer con Google Chrome, Microsoft Edge o Opera.

**[AVVIA OPENFIRE ESP32 WEB FLASHER](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebFlasher/?lang=it)**

Nel Web Flasher scegli **Scope** e la scheda **Waveshare ESP32-C5-ZERO**. Usa firmware della stessa release della pistola.

---

#### *PER UTENTI ESPERTI:*
Se il tuo browser non supporta il Web Flasher, o preferisci la riga di comando, puoi installare manualmente il firmware.

### Procedura Semplificata con Script
Il metodo più veloce, senza nient'altro da installare sul computer.

1. Vai alla pagina delle **[Releases](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/releases)**.
2. Scarica lo ZIP "Procedura Semplificata" per lo Scope e il tuo sistema operativo (es. `OpenFIRE-SCOPE-WAVESHARE_ESP32_C5_ZERO_N4-windows-64bit.zip`).
3. Estrai tutto lo ZIP in una cartella del computer.
4. Collega la porta **USB-C** dello Scope al computer.
5. Esegui lo script `flash_firmware` (`.bat` su Windows, `.sh` su Linux e macOS) e segui le istruzioni a schermo.

### Risoluzione dei Problemi
* **L'installazione non parte (`Connecting...`):** tieni premuto il piccolo pulsante **BOOT** sulla Waveshare ESP32-C5-ZERO, premi e rilascia **RST** (oppure collega il cavo USB tenendo premuto **BOOT**) e rilascia **BOOT** appena parte la scrittura.
* **OpenFIRE Scope Daemon attivo:** prima di programmare qualsiasi scheda ESP32-C5 via USB, scegli **"Sospendi (rilascia le porte)"** dal menu dell'icona dello Scope Daemon, così non impegna la porta seriale durante il flash.
* **Falso positivo dell'antivirus (Windows):** lo script usa l'`esptool.exe` originale di Espressif, che alcuni antivirus possono segnalare. Scarica il pacchetto dalla pagina Releases ufficiale e verificane la provenienza prima di consentirne l'esecuzione; non disattivare l'antivirus globalmente.
* **Installazione manuale:** nella pagina Releases è disponibile anche il singolo file `.bin`, per esptool o programmi grafici (indirizzo `0x0`).

---

## Sequenza di Avvio, Associazione e Schermate

Lo Scope non ha pulsanti né configurazioni Wi-Fi manuali: fa tutto da solo. Quando accendi la lightgun:

1. **Logo e `WAIT`:** sullo schermo rotondo compare il logo OpenFIRE. Lo Scope attende un istante che l'ESP32-S3 della lightgun gli comunichi il numero di giocatore (`P1`–`P4`).
2. **Ricerca (`SEARCH P1` + logo che gira):** appena ricevuto il giocatore, il logo inizia a ruotare e lo Scope cerca sui canali a 5 GHz (`36, 40, 44, 48`) uno **Scope Dongle** libero (oppure quello a cui era già abbinato).
3. **Abbinato (`P1 CH 36`):** il logo si ferma dritto e sul display compaiono in verde il numero di giocatore e il canale 5 GHz scelto.
4. **Video dal vivo / `NO SIGNAL`:**
   * Appena il demone sul PC invia il video (da un gioco compatibile o dalla cattura schermo su Windows), il display passa subito alla vista del mirino ruotandola automaticamente in base all'inclinazione della pistola.
   * Quando metti il gioco in pausa, il mirino tiene ferma l'ultima immagine in modo pulito.
   * Se il PC non sta inviando video, compare il logo OpenFIRE con la scritta **`NO SIGNAL`** in rosso. Su Windows, per vedere un gioco che non manda il suo video al demone, spunta **Cattura dello schermo attiva** nel menu dell'icona del demone, oppure fai partire la cattura da sola in **Impostazioni > Cattura dello schermo**; fino ad allora il mirino mostra `NO SIGNAL`. Su Linux e macOS il mirino mostra solo i giochi che mandano il loro video al demone.
   * **Standby automatico (risparmio energetico):** quando la lightgun a batteria entra in standby, lo Scope spegne automaticamente display e radio Wi-Fi ed entra in light sleep a basso consumo. Premendo il grilletto della lightgun entrambi si risvegliano e lo Scope si ricollega subito allo stesso Scope Dongle.
5. **Codici diagnostici (gialli, sopra il logo):** mentre lo Scope è in ricerca, sopra il logo può comparire un breve codice giallo. Dopo una normale accensione non compare nulla. I codici restano finché lo Scope non viene spento, così puoi leggerli dopo una caduta del collegamento:
   * **`R<n>`** — lo Scope si è riavviato da solo: `R4` crash, `R5`/`R6`/`R7` watchdog, `R9` tensione di alimentazione troppo bassa (brownout: controlla batteria, cavi e alimentazione), `R14` disturbo sull'alimentazione, `R15` blocco della CPU.
   * **`D<n>`** — causa Wi-Fi dell'ultimo collegamento perso: `D200` segnale perso (beacon timeout: distanza, ostacoli, interferenze o antenna), `D4` collegamento inattivo troppo a lungo, `D2`/`D3`/`D6`/`D7` scollegato dallo Scope Dongle (per esempio dopo che è stato staccato o riavviato).
   * Altri numeri: `R` segue `esp_reset_reason()` di ESP-IDF, `D` le cause di scollegamento Wi-Fi di ESP-IDF.
   * Indica il codice quando segnali un problema.

> [!TIP]
> **Ordine di accensione consigliato:** 1) inserisci lo **Scope Dongle** nel PC e avvia l'**OpenFIRE Scope Daemon**; 2) accendi la lightgun (con lo Scope). Con più giocatori (fino a 4), usa uno Scope Dongle per ogni Scope: ogni coppia si aggancia automaticamente su un canale 5 GHz dedicato.

> [!IMPORTANT]
> **Associazione fissa fino al riavvio**
>
> Una volta abbinati, Scope e Scope Dongle restano legati in modo esclusivo fino al riavvio. Se il segnale radio cade per un attimo — o se riavvii lo Scope con lo stesso numero di giocatore — questo si ricollega automaticamente allo stesso Scope Dongle senza rubare quello di un altro giocatore. Se lo Scope torna con un numero di giocatore diverso, il suo vecchio Scope Dongle lo rifiuta e resta riservato, e lo Scope si abbina a uno Scope Dongle libero. Per associare uno Scope a uno Scope Dongle diverso, riavvia entrambi i dispositivi.

### Ringraziamenti
Grazie a **mccutheon** (Discord) del Team OpenFIRE per l'idea del mirino video e per l'entusiasmo che ha fatto nascere questo progetto.

---
### Domande o Problemi?
Per supporto tecnico e per unirti alla community, consulta la [sezione Community e Supporto](../README.md#community-support-italiano) nella Home del progetto.
