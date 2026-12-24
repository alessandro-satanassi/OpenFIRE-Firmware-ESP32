<!--
  EN: News of the next release. When the release is published, the workflow copies
      the English part in place of <RELEASE_NEWS_EN> and the Italian part in place of
      <RELEASE_NEWS_IT> in .github/release_templates/GLOBAL_template.md.
      Write only between the start line and the END line of each language.
      Do NOT delete or change the four marker lines (RELEASE_NEWS_EN, END RELEASE_NEWS_EN,
      RELEASE_NEWS_IT and END RELEASE_NEWS_IT, written as HTML comments): each must stay
      exactly as it is, alone on its line. A part left empty becomes an empty line.
  IT: Novità della prossima release. Quando la release viene pubblicata, il workflow copia
      la parte inglese al posto di <RELEASE_NEWS_EN> e quella italiana al posto di
      <RELEASE_NEWS_IT> in .github/release_templates/GLOBAL_template.md.
      Scrivi solo tra la riga di inizio e la riga END di ogni lingua.
      NON cancellare e NON modificare le quattro righe di separazione (RELEASE_NEWS_EN,
      END RELEASE_NEWS_EN, RELEASE_NEWS_IT e END RELEASE_NEWS_IT, scritte come commenti HTML):
      ognuna deve restare esattamente com'è, da sola sulla sua riga. Una parte lasciata
      vuota diventa una riga vuota.
-->

<!-- EN: English text below. Do NOT delete or change the next line or the END line. -->
<!-- RELEASE_NEWS_EN -->

### What's New in 7.2.1

* **Force feedback programs (MAMEHOOKER and similar) more reliable:** recoil, rumble, LEDs, life and ammo follow the game better, also through the dongle, and nothing starts by itself when you come back from the pause. The settings changed by a game no longer remain for the next one.
* **Life and ammo on the gun display:** updating them no longer holds up the aim.
* **Scope:** after standby it connects to its Scope Dongle again, instead of staying on `SEARCH P1`.
* **Gamepad mode through the dongle:** less radio traffic with the aim still, and the gun now goes into standby in this mode too.
* **Updating from 7.2.0:** a normal update keeps settings, pins and calibration profiles. Update the lightgun and, if you have it, the scope; it is best to use the same release on all your devices.

### New Features of 7.2

* **Video scope (new):** a small round display mounted on the gun as a sight. It shows the game magnified around where you aim, like a real rifle scope, and keeps the image upright when you tilt the gun. It connects to the gun with four wires, takes its player number from the gun and switches off and goes to standby together with it. It works with the gun both on the USB cable and through the dongle; the video always arrives through the Scope Dongle. Up to four scopes, one per player. A ready-to-print 3D enclosure is available: [OpenFIRE-Scope-3D](https://github.com/alessandro-satanassi/OpenFIRE-Scope-3D#-english). See [Scope](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/blob/main/scope/README.md#english-version).
* **Scope Dongle (new):** plugged into the computer, it sends the video to the scope without cables and pairs with it by itself. Use one Scope Dongle per scope. It can be a ready-made LILYGO T-Dongle-C5 or a Waveshare ESP32-C5-Zero. See [Scope Dongle](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/blob/main/scope_dongle/README.md#english-version).
* **OpenFIRE Scope Daemon (new):** the free PC program that sends the video to the scopes, for Windows, Linux and macOS. Download it and run it: [latest release](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest).
* **Lightgun:** two new pins in the WebApp **Board Layout**, **Scope UART TX** and **Scope UART RX**, to connect the scope. See [Video scope](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/blob/main/lightgun/src/README.md#video-scope).
* **A game to try the scope (new):** [OpenFIRE – Sniper Protocol](https://github.com/alessandro-satanassi/OpenFIRE-SniperProtocol#english) is a free arcade shooter made for the scope, for Windows, Linux and macOS. It sends its video to the scope by itself and drives recoil, rumble, LEDs and the ammo display without installing MAMEHOOKER. No scope yet? It also plays with the gun alone or with just a mouse. Download it: [latest release](https://github.com/alessandro-satanassi/OpenFIRE-SniperProtocol/releases/latest).

### Other Changes of 7.2

* **Lightgun on Waveshare ESP32-S3 Zero N4R2 (4 MB):** more room for the firmware. A normal update keeps settings and calibrations.
* **Lightgun, dongle and pedal:** updated base software. Nothing changes in use.
* **Pedal:** more reliable power saving.
* Full list of changes in the [changelog](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/blob/main/CHANGELOG.md#english-version).

### Installation and Usage Notes

* **Updating from 7.1.2:** a normal update keeps settings, pins and calibration profiles, and there is no need to calibrate again. Update the lightgun, the dongle and the pedal: all three firmware change.
* Use lightgun, dongle, pedal, scope and scope dongle firmware from this same release.
* **Using the scope:** you need the free **OpenFIRE Scope Daemon** program on the PC: without it the scope shows no video. The first time, [download it](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest). Then, every time, in this order: 1) plug in the Scope Dongle; 2) start the Scope Daemon and leave it running; 3) switch on the gun with the scope; 4) start the game. Step by step: [Quick Start of the scope](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/blob/main/scope/README.md#quick-start).
* **Connecting the scope:** in the WebApp assign two free pins to **Scope UART TX** and **Scope UART RX**, and cross TX and RX between the scope and the gun (TX to RX, RX to TX).
* **Installing the scope and Scope Dongle firmware:** if the Scope Daemon is running, first choose **Suspend (release the ports)** in the menu of its icon. The first time, hold **BOOT** on the Waveshare ESP32-C5-Zero and press **RST**; on the LILYGO T-Dongle-C5 hold **BOOT** while plugging it in.
* **Seeing the game in the scope on Windows:** if the game does not send its video to the Scope Daemon, tick **Screen capture on** in the menu of the daemon icon (it is off every time the daemon starts), or let the capture start by itself in **Settings > Screen capture**. Until then the scope shows `NO SIGNAL`. On Linux and macOS the scope shows only games that send their video to the daemon.

<!-- END RELEASE_NEWS_EN -->

<!-- IT: Testo italiano qui sotto. NON cancellare e NON modificare la riga seguente né la riga END. -->
<!-- RELEASE_NEWS_IT -->

### Novità della 7.2.1

* **Programmi di force feedback (MAMEHOOKER e simili) più affidabili:** rinculo, vibrazione, LED, vite e munizioni seguono meglio il gioco, anche tramite il dongle, e nulla parte da solo quando torni dalla pausa. Le impostazioni cambiate da un gioco non restano più per quello successivo.
* **Vite e munizioni sul display della pistola:** il loro aggiornamento non trattiene più la mira.
* **Scope:** dopo lo standby si ricollega al suo Scope Dongle, invece di restare su `SEARCH P1`.
* **Modalità gamepad tramite il dongle:** meno traffico radio a mira ferma, e ora la pistola va in standby anche in questa modalità.
* **Aggiornamento dalla 7.2.0:** un aggiornamento normale mantiene impostazioni, pin e profili di calibrazione. Aggiorna la lightgun e, se ce l'hai, lo scope; conviene usare la stessa release su tutti i dispositivi.

### Nuove funzionalità della 7.2

* **Mirino video (nuovo):** un piccolo display rotondo montato sulla pistola come mirino. Mostra il gioco ingrandito intorno al punto in cui miri, come un vero cannocchiale, e tiene l'immagine dritta quando inclini la pistola. Si collega alla pistola con quattro fili, prende da lei il numero del giocatore e si spegne e va in standby insieme a lei. Funziona con la pistola sia sul cavo USB sia tramite il dongle; il video arriva sempre tramite lo Scope Dongle. Fino a quattro mirini, uno per giocatore. È disponibile una custodia pronta da stampare in 3D: [OpenFIRE-Scope-3D](https://github.com/alessandro-satanassi/OpenFIRE-Scope-3D#-italiano). Vedi [Scope](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/blob/main/scope/README.md#versione-italiana).
* **Scope Dongle (nuovo):** inserito nel computer, manda il video al mirino senza fili e si abbina da solo. Serve uno Scope Dongle per ogni mirino. Può essere una LILYGO T-Dongle-C5 già pronta oppure una Waveshare ESP32-C5-Zero. Vedi [Scope Dongle](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/blob/main/scope_dongle/README.md#versione-italiana).
* **OpenFIRE Scope Daemon (nuovo):** il programma gratuito per PC che manda il video ai mirini, per Windows, Linux e macOS. Scaricalo ed eseguilo: [ultima release](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest).
* **Lightgun:** due nuovi pin in **Layout Scheda** della WebApp, **UART TX SCOPE** e **UART RX SCOPE**, per collegare il mirino. Vedi [Mirino video](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/blob/main/lightgun/src/README.md#mirino-video).
* **Un gioco per provare il mirino (nuovo):** [OpenFIRE – Sniper Protocol](https://github.com/alessandro-satanassi/OpenFIRE-SniperProtocol#italiano) è uno sparatutto arcade gratuito fatto apposta per il mirino, per Windows, Linux e macOS. Manda da solo il suo video al mirino e comanda rinculo, vibrazione, LED e munizioni sul display senza installare MAMEHOOKER. Non hai ancora il mirino? Si gioca anche con la sola pistola o con il solo mouse. Scaricalo: [ultima release](https://github.com/alessandro-satanassi/OpenFIRE-SniperProtocol/releases/latest).

### Altre modifiche della 7.2

* **Lightgun su Waveshare ESP32-S3 Zero N4R2 (4 MB):** più spazio per il firmware. Un aggiornamento normale conserva impostazioni e calibrazioni.
* **Lightgun, dongle e pedale:** software di base aggiornato. Nell'uso non cambia nulla.
* **Pedale:** risparmio energetico più affidabile.
* Elenco completo delle modifiche nella [cronologia modifiche](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/blob/main/CHANGELOG.md#versione-italiana).

### Note di installazione e utilizzo

* **Aggiornamento dalla 7.1.2:** un aggiornamento normale mantiene impostazioni, pin e profili di calibrazione, e non serve calibrare di nuovo. Aggiorna lightgun, dongle e pedale: cambiano tutti e tre i firmware.
* Usa firmware di questa stessa release per lightgun, dongle, pedale, scope e scope dongle.
* **Usare il mirino:** serve il programma gratuito **OpenFIRE Scope Daemon** sul PC: senza, il mirino non mostra il video. La prima volta [scaricalo](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest). Poi, ogni volta, in quest'ordine: 1) inserisci lo Scope Dongle; 2) avvia lo Scope Daemon e lascialo aperto; 3) accendi la pistola con il mirino; 4) avvia il gioco. Passo per passo: [Avvio rapido del mirino](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/blob/main/scope/README.md#avvio-rapido).
* **Collegare il mirino:** nella WebApp assegna due pin liberi a **UART TX SCOPE** e **UART RX SCOPE**, e incrocia TX e RX tra il mirino e la pistola (TX su RX, RX su TX).
* **Installare il firmware di mirino e Scope Dongle:** se lo Scope Daemon è in esecuzione, scegli prima **Sospendi (rilascia le porte)** nel menu della sua icona. La prima volta tieni premuto **BOOT** sulla Waveshare ESP32-C5-Zero e premi **RST**; sulla LILYGO T-Dongle-C5 tieni premuto **BOOT** mentre la inserisci.
* **Vedere il gioco nel mirino su Windows:** se il gioco non manda il suo video allo Scope Daemon, spunta **Cattura dello schermo attiva** nel menu dell'icona del demone (è spenta a ogni avvio del demone), oppure fai partire la cattura da sola in **Impostazioni > Cattura dello schermo**. Fino ad allora il mirino mostra `NO SIGNAL`. Su Linux e macOS il mirino mostra solo i giochi che mandano il loro video al demone.

<!-- END RELEASE_NEWS_IT -->
