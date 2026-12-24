<a id="english-version"></a>

<p align="center">
  <a href="#english-version"><img src="docs/img/gb.png" width="20" alt="English"> English Version</a> &nbsp;•&nbsp; <a href="#versione-italiana"><img src="docs/img/it.png" width="20" alt="Italiano"> Versione Italiana</a>
</p>

# CHANGELOG

All notable changes to this project will be documented in this file.

## [Unreleased]
### Added
### Changed
### Fixed
### Breaking Changes

---

## [7.2.1] - 2026-12-24

### Changed

* **Life and ammo on the gun display (force feedback programs such as MAMEHOOKER):** the counters are now prepared in memory and only the parts that change are sent to the OLED display, a little at a time between two camera readings. Updating the display no longer holds up the aim.
* **Less radio traffic in gamepad mode:** playing through the dongle with the aim still, the gun no longer sends the same position again and again, as already happens in mouse mode. Buttons and stick are always sent at once, also with the aim still. With the USB cable nothing changes.
* Updated library: LovyanGFX 1.3.2 (lightgun, dongle, scope and Scope Dongle).

### Fixed

* **Force feedback programs (MAMEHOOKER and similar):**
  * A command that reaches the gun in two pieces is now put back together. Before, it could be lost or read with a wrong number: a recoil or a rumble that did not start or did not stop, or wrong life, ammo and LED colours.
  * Recoil and rumble requested before or during the pause no longer start by themselves when you return to the game. The LEDs take the colour of the game again.
  * The settings changed by a game with `M6`, `M8` and `XI` (rumble only, autofire, autofire interval) now last until the end of that game: then your own settings come back. Saving during a game stores your settings, not those of the game. What you change yourself in the pause menu stays.
  * Changing mode with `M6` during a recoil no longer makes it start again.
  * The end command `E` is also recognized when it is followed by `;`, `,` or `|`.
  * The pulse times of the LEDs (`R2`, `R3` and `R4`) are now applied; before, they were ignored.
* **Scope not reconnecting after standby:** after waking up with the gun, the scope could stay on `SEARCH P1` until it was switched off and on again. Now it finds its Scope Dongle again.
* **Wireless standby in gamepad mode:** on battery, the gun now goes into standby in gamepad mode too when it is not used. Before, the position sent continuously kept it awake.
* **Wireless standby with a camera that does not answer:** the error text sent every few seconds no longer keeps the gun awake. The WebApp and the desktop App still show the camera error; the text is now only in debug builds (`DEBUG_SERIAL`).

### Updating from 7.2.0

* A normal update is enough: settings, pins and calibration profiles are kept, and there is no need to calibrate again.
* Update the lightgun and, if you have it, the scope: the fixes are in these two. In the dongle and the Scope Dongle only the display library changes, in the pedal only the version number. Even so, use the same release on all your devices.
* The configuration files of your games (ini) do not change.
* Coming from 7.1.2 or earlier, also follow [Updating from 7.1.2](#updating-from-712) of 7.2.0.

---

## [7.2.0] - 2026-12-16

### Added

* **Video scope (new):** an optional small round display mounted on the gun as a sight. It shows the game magnified around where you aim, like a real rifle scope, and keeps the image upright when you tilt the gun. It connects to the gun with four wires (5V, GND, TX and RX), shows the same player number as the gun, and goes to standby and wakes up with the gun. It works with the gun both on the USB cable and through the dongle. Up to four scopes, one per player. See [Scope](scope/README.md#english-version).
* **Scope Dongle (new):** plugged into the computer, it sends the game video to the scope without cables; scope and Scope Dongle pair by themselves. One Scope Dongle for each scope. It can be a ready-made LILYGO T-Dongle-C5 or a Waveshare ESP32-C5-Zero. See [Scope Dongle](scope_dongle/README.md#english-version).
* **OpenFIRE Scope Daemon (new):** the free PC program, for Windows, Linux and macOS, that sends the game video to the scopes through the Scope Dongles. Download it and run it: [latest release](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest).
* **Scope pins on the lightgun (WebApp):** two new pins in **Board Layout**, **Scope UART TX** and **Scope UART RX**, to connect the scope. Through them the gun tells the scope its player number, how much the gun is tilted, and when it goes to standby. See [Video scope](lightgun/src/README.md#video-scope).

### Changed

* **More flash space for the lightgun on 4 MB boards (Waveshare ESP32-S3 Zero N4R2):** new partition table `gun_OF_4MB.csv` with one application slot of 3.25 MB instead of two of 1.63 MB; the second slot was never used, because the firmware is not updated over the air. LittleFS (settings and calibration profiles), NVS and coredump keep the same position and size, so an update from 7.1.x keeps everything. The firmware itself is unchanged. The 4 MB dongle and pedal keep `default_OF_4MB.csv`.
* **Platform updated (lightgun, dongle and pedal on ESP32-S3):** Arduino core for ESP32 4.0.0 (ESP-IDF 6.1.1, pioarduino 61.04.00) instead of 3.3.13 (ESP-IDF 5.5.6). The lightgun firmware grows by about 80 KB, mostly because of the new cryptography and Wi-Fi libraries of ESP-IDF 6: this is why the Zero N4R2 lightgun needs the new partition table above.
* Updated libraries: Adafruit TinyUSB 3.8.3 (lightgun, dongle and pedal), LovyanGFX 1.3.1 (lightgun and dongle), Adafruit GFX 2.0.1, Adafruit SSD1306 2.5.18 and Adafruit NeoPixel 1.16.0 (lightgun) and arduino-pico 6.5.0 (RP2040 boards).

### Fixed

* **Pedal power saving more robust:** the pedal now checks that light sleep really starts and, if it cannot, wakes up as the gun already does; between two sleeps it lets the system idle tasks run. Nothing changes in normal use.
* **Radio diagnostics on the gun display (`DEBUG_WIFI_ESPNOW`, debug builds only):** the last RSSI value no longer shows `--` for an instant when a packet arrives while the line is being updated.

### Updating from 7.1.2

* A normal update is enough: settings, pins and calibration profiles are kept, and there is no need to calibrate again.
* Update the lightgun, the dongle and the pedal: in this release all three firmware change. Use lightgun, dongle, pedal, scope and Scope Dongle firmware from this same release.
* **Adding a scope:** follow the [Scope](scope/README.md#english-version) guide. In the WebApp assign two free pins to **Scope UART TX** and **Scope UART RX**, and cross TX and RX between the scope and the gun (TX to RX, RX to TX). Without a scope nothing changes.
* Coming from 7.1.1 or earlier, also follow [Updating from 7.1.1](#updating-from-711) of 7.1.2.

---

## [7.1.2] - 2026-11-19

### Added

* **Aim test (WebApp and desktop App):** a new **Open Aim Test...** button in **Gun Tests**, next to **Open IR Camera Tester...**, opens a fullscreen grid with nine targets to check the aim, the buttons and the recoil together. The crosshair follows the aim of the current profile and turns orange when only two or three emitters are seen; the trigger leaves a hit mark that fades out and fires the solenoid, or the rumble, if enabled, when the solenoid is disabled; the other buttons show their name. **H** hides the key line, **F** turns the recoil off and on, **Esc** closes. In test mode the lightgun firmware now also sends the buttons, and tells when the aim was not updated in that frame, so the test shows *Aim unavailable* instead of an old position: the IR camera tester and the calibration do not change. The buttons and *Aim unavailable* need the 7.1.2 lightgun firmware. See [Test Mode](lightgun/src/README.md#test-mode).
* **Polling rate test (WebApp and desktop App):** measures how often the gun really sends its aim to the computer, before connecting it to the App: in the WebApp with **Measure Polling Rate** in the menu bar (also on the home page of the published WebApp; not on the page stored in the gun, where the browser does not see every report: that page now has **Disconnect** too, which leaves it undocked until **Connect**), in the desktop App with the button next to the COM port; both are disabled while a gun is connected. With the gun not connected to the App and in mouse output, keep moving it inside the test: it shows the current rate, the average of the last 3 s of movement, maximum and minimum of the last 10 s and a graph that runs only while the gun moves. The average and the graph line are green from 180 Hz, orange from 60 Hz and red below; the expected value is about 209 Hz, the frame rate of the camera, with the USB cable and with the dongle. Nothing is sent to the gun and the firmware does not change. On Windows the desktop App reads every report with Raw Input; on Linux and macOS it can measure less. See [Operations Manual](lightgun/src/README.md#operations-manual).
* **Wireless transmit power of the lightgun (WebApp and desktop App):** in **Gun Settings → Input / Output**, shown with **View > Show Unsafe Settings**, choose the power with which the gun transmits to the dongle and the pedal: one of the levels the ESP32-S3 radio really uses, from 2 to 20 dBm; the default, 16.5 dBm, is the power used so far. It takes effect at the next start of the gun. See [Operations Manual](lightgun/src/README.md#camera-display-and-startup-settings).
* **Radio diagnostics for developers:** building the lightgun or the dongle with `-D DEBUG_WIFI_ESPNOW` in `platformio.ini`, the display shows the radio counters: datagrams sent, lost and received, transmit and receive errors, and the signal of the other device. It is off in the released firmware.

### Changed

* **Better automatic channel choice on the dongle:** at start-up the dongle now measures how long each channel is really busy, from the length and the rate of every frame (also control frames and damaged ones), how strong that traffic is and the noise floor of the radio, in three passes of 250 ms per channel spread over about 10 s, instead of counting frames. Three Wi-Fi scans are averaged for every network, so a network missed by one scan or a signal that varies weighs less. Every source of interference is weighted by its distance in channels, as a 20 MHz receiver really sees it: one or two channels away from a busy network, where neither side hears the other and frames collide, now counts more than sharing the channel of that network, where the two take turns. 40 MHz networks are counted on both halves of their band, and the beacons and data of a known network heard on a nearby channel are counted only at its real channel. Traffic is kept apart for every signal strength, in steps of 1 dBm as the radio reports it, so a lot of weak traffic can no longer hide a little strong traffic. Every pass starts from a different channel, so the same channel is heard at changing intervals. With no network around, the dongle stays on channel 11, as with the fixed channel. The search now takes about 17 s instead of about 14 s: the few seconds more make the choice more reliable, while a longer search would add little. No Wi-Fi setting is written to flash any more.
* **New display pins on the Waveshare ESP32-S3 Zero dongle:** the display now uses six pins next to each other, beside VCC and GND: SCL on GPIO 1, SDA on GPIO 2, RES on GPIO 3, DC on GPIO 4, CS on GPIO 5 and BLK on GPIO 6 (until 7.1.1: SDA GPIO 4, SCL GPIO 5, CS GPIO 6, DC GPIO 7, RES GPIO 8, BLK GPIO 9). A dongle wired for 7.1.1 must be rewired, see [Updating from 7.1.1](#updating-from-711). The previous diagram is kept as `DONGLE-esp32-s3-zero_V_7_1_1.svg`. The other dongle boards do not change.
* **Colour logo on the dongle's main screen:** the logo on the main screen of the dongle display is now in colour, like the one shown at start-up, instead of red only.
* Updated platform and libraries: Arduino core for ESP32 3.3.13 (ESP-IDF 5.5.6) and Adafruit TinyUSB 3.8.0 (lightgun, dongle and pedal), LovyanGFX 1.3.0 (lightgun and dongle), Adafruit GFX 1.13.0 (lightgun) and arduino-pico 6.4.0 (RP2040 boards).

### Fixed

* **Data from the computer through the dongle no longer held back:** when the radio queue was full, part of the data sent by the desktop App or by MAMEHooker to a wireless gun could stay waiting until the next data from the computer. Now the rest is sent as soon as there is room.
* **Keyboard and gamepad over the dongle:** with the unified wireless packet, keyboard and gamepad reports now send the whole state of mouse, keyboard and gamepad together, as the mouse already did.
* **Damaged wireless packets are discarded:** a corrupted or foreign packet is now dropped before it is decoded, instead of writing past its end. Valid packets are decoded exactly as before. This applies to the lightgun, the dongle and the pedal.
* **Keys no longer left held over the dongle:** with the aim still or off the screen, after every change of keys, gamepad or mouse buttons the gun now sends its whole state again a few times, from 12 ms up to about 170 ms later, so a release lost to radio interference no longer leaves a key held on the computer. The dongle passes on only what changed, so the copies change nothing there.
* **Channels 12 and 13 on the dongle and the pedal:** the radio driver starts in world-safe mode, where channels 12 and 13 are only listened to, and it kept the country in flash, so whether those channels could be used depended on the board's past. The country (Italy, channels 1-13) is now set on the dongle, also before its channel search, and on the pedal, as it already was on the lightgun: the dongle can search and choose 12 and 13, and the pedal can follow a gun on those channels. Country and number of channels can be changed at build time with `-D OPENFIRE_WIFI_COUNTRY=\"XX\"` and `-D OPENFIRE_WIFI_COUNTRY_CHANNELS=N`.

### Updating from 7.1.1

* A normal update is enough: settings, pins and calibration profiles are kept, and there is no need to calibrate again. The wireless transmit power starts at 16.5 dBm, the power used so far.
* Update the lightgun, the dongle and the pedal: in this release all three firmware change.
* **Waveshare ESP32-S3 Zero dongle with display:** move the display wires to the new pins before updating, as in the [new diagram](dongle/docs/board_scheme/DONGLE-esp32-s3-zero.svg): SCL GPIO 1, SDA GPIO 2, RES GPIO 3, DC GPIO 4, CS GPIO 5, BLK GPIO 6; VCC and GND do not change. With the old wiring the display stays blank, while the dongle still works. Without a display nothing changes.
* At start-up the dongle now needs about 20 seconds before it waits for a gun (about 17 s of channel search, plus 3 s of logo with the display): wait for it before switching on the pedal and the gun.
* Coming from 7.1.0 or 7.0.0, also follow [Updating from 7.1.0](#updating-from-710) of 7.1.1 and [Updating from 7.0.0](#updating-from-700) of 7.1.0.

---

## [7.1.1] - 2026-11-07

### Added

* **Tolerant calibration (WebApp):** a new **Tolerant calibration** option below the *Calibrate Profile* buttons of the **Calibration Profiles** tab, for those who cannot step back far enough for the standard calibration. The two shots at the centre still need all four emitters; at the edges two emitters in view are enough, and at the corners even fewer: a corner with fewer than two emitters turns the crosshair grey, can be skipped and is left out of the calculation. The emitters out of view are rebuilt from the last complete shape. At the edges, with at least two emitters in view, a shot is still refused while the gun is rotated too much, while the aim is still far from the target, or while the position has not been updated yet (`HOLD AIM STEADY` on the OLED display); a corner shot is never refused: when these checks fail, that corner is left out of the calculation. When the camera sees at least two emitters at the corners too, the result is usually very close to the standard calibration; when there is not enough data the verification shows *Calibration not completed* and A or B repeats it. The option is off every time the WebApp opens, and the calibration from the gun stays standard. It needs the 7.1.1 lightgun firmware: with an older one the calibration stays standard. See [Tolerant calibration](lightgun/src/README.md#tolerant-calibration).

### Changed

* **Longer solenoid timings in the WebApp:** **Solenoid Autofire Wait Time** in **Gun Settings** now goes up to 9999 ms and **Solenoid ON Length** up to 500 ms, instead of 99 ms. Heavy arcade solenoids, such as the 24 V ones of *Time Crisis 4*, need more time for their return stroke: with 99 ms the hold-to-repeat recoil became a weak buzz instead of distinct kicks. A value above 99 ms already stored in the gun is no longer lowered to 99 when the WebApp loads the settings. The firmware does not change.

### Fixed

* **More precise aim with the PAJ7025R3 camera when emitters leave the view:** when the camera sees only two or three emitters, for example close to the screen or aiming at its edges, the hidden ones are now rebuilt taking the camera lens into account. With the wide-angle lens of the PAJ7025R3 they could end up far from their real place: near the edges the pointer moved off target, and the tolerant calibration could refuse edge shots for a rotation that was not there. With all four emitters in view nothing changes; with the DFRobot camera the difference is minimal and the PAJ7025R2 does not change.

### Updating from 7.1.0

* A normal update is enough: settings, pins and calibration profiles are kept, and there is no need to calibrate again.
* Only the lightgun firmware changes: the dongle and pedal firmware are the same as 7.1.0 apart from the version number.
* Coming from 7.0.0, also follow [Updating from 7.0.0](#updating-from-700) of 7.1.0.

---

## [7.1.0] - 2026-11-07

### Added

* **Calibration with the four corners:** calibrating from the WebApp, the desktop App or the gun now uses ten targets: centre, the four edges, the four corners and centre again. The corners measure how the emitters sit around the screen and correct small differences in their placement. Every shot is used to refine the result, so a single imprecise shot or a camera mounted slightly crooked weighs much less, and the aim is more accurate across the whole screen, corners included. With an OLED display the steps go from 1/10 to 10/10 and the corners show `CORNER`; in the WebApp ten dots show the progress and the target glides to the next point.
* **Parallax correction (camera below the sight):** a new setting in **Gun Settings → CAMERA Model**, behind **Unlock CAMERA Modification**. With the camera mounted lower than the sight, it keeps the aim on target when you play closer to or farther from the screen than where you calibrated. Leave it at **0** (default) when the camera is on the sight line; after changing it, calibrate each profile once.
* **Camera lens refinement:** in **Gun Settings → CAMERA Model**, behind **Unlock CAMERA Modification**, **Refine lens...** opens a fullscreen window that guides you in three steps, each with one instruction: paint the screen until every square is green, bring the white crosshair into the yellow circles (or come closer / step back when asked), then rotate the gun on its own axis (like turning a key) to each side and, holding it there, move the crosshair slowly until that side of the dial is green. When everything is green the collection ends by itself. The WebApp then computes the lens values of your own camera (K1, then K2 and the focal ratio: only those the data really determine) and shows them on one screen, next to the current ones: when they do not clearly improve on the current ones it suggests keeping the current ones (**Keep current**), so the profiles need no new calibration, but **Apply** can still use them; when no reliable change is found it says so and keeps the current values; if the computation fails **ERROR** appears in their place. The values belong to the camera fitted in the gun, not to a profile: choosing another camera model brings back its default values, and so does **Default values**. Useful above all with the wide-angle PAJ7025R3. Do it **before** calibrating, then save and calibrate each profile again.
* **Wireless power saving for the lightgun:** when the gun runs on battery and plays through the dongle, it goes into standby after the chosen period of inactivity, for example when you put it down. Choose the time in **Gun Settings → Input / Output → Wireless power saving, standby after:** (**Disabled**, 5, 15, 30 or 60 minutes; default 15). In standby the radio and the OLED display are off and the board's LED blinks faintly amber every few seconds. Pull the trigger to resume, still paired to the same dongle: the wake-up pull is not sent as a shot. If the dongle no longer answers (computer switched off, dongle restarted), the gun restarts as at power-on.
* **Wireless pedal power saving:** when left on, the pedal switches off its radio after 15 minutes without presses (player LED blinking) and wakes up with a press, still paired to the same gun. If no gun pairs with it within 5 minutes, it stops searching (LEDs 1 and 4 blinking) and a press restarts it. The pedal also runs at 80 MHz to use less battery.
* **Calibration refuses a shot while the gun is rotated too much** around the barrel (beyond about 15 degrees with a 16:9 screen, 18 with 4:3): the WebApp window explains why, and the OLED display shows `HOLD GUN UPRIGHT`. In the calibration started from the gun, a target shot is now also refused while the camera does not see all four emitters (`LED NOT SEEN` on the OLED display).
* **Rumble, Solenoid and Autofire switches in Gun Tests:** the WebApp's **Gun Tests** tab now shows the three hardware switches next to the buttons: green when on, grey when off, dashed when no pin is assigned. They follow the **NC** setting like the buttons. The Analog Stick view is now square and as tall as the buttons, with the temperature below it. The switch state needs the 7.1.0 lightgun firmware: with an older one the switches appear dashed.

### Changed

* **IR emitter alignment assistant adapts to your playing distance:** choose the distance in 10 cm steps up to 10 m, or press **Set ideal minimum distance** to find the closest one with a good movement margin. The Square positions and their centimetre measurements follow the distance, putting aiming precision first and LED visibility second, and the LEDs never move closer together as you step back. Green, orange and red show how much room you have to move; when you are too close the assistant shows the first usable placement farther back. **Force legacy placement** brings back the fixed 0.711 base/height ratio for Square and the edge centres for Diamond. See [IR Emitter Setup](lightgun/src/README.md#ir-emitter-setup).
* **Steadier tracking when some emitters leave the view:** when the camera sees only two or three emitters, for example close to the screen edges, the missing ones are rebuilt from the last complete shape, taking perspective into account, for a steadier and more accurate pointer.
* **The Diamond layout now uses the refined tracking** of the Square layout too.
* The Square layout takes the camera lens into account for the real shape of the emitter rectangle, and the jitter filter adapts to the wide-angle lens of the PAJ7025R3.
* The minimum calibration distance for each camera and screen size is listed in the manual ([How to Calibrate](lightgun/src/README.md#how-to-calibrate)).
* Updated libraries: LovyanGFX 1.2.36 (lightgun and dongle) and arduino-pico 6.3.1 (RP2040 boards).

### Updating from 7.0.0

* A normal update is enough: settings, pins and calibration profiles are kept. Calibrate each profile again to get the corner refinement and, if you use it, the parallax correction.
* **Lightgun on a 4 MB board (Waveshare ESP32-S3 Zero N4R2):** this version changes the flash partitions, so do a clean installation: settings, pins and calibration profiles go back to their defaults. Note them down before updating. The 4 MB dongle and pedal are not affected.
* Use lightgun, dongle and pedal firmware from the same release.
* The lens refinement is optional: without it each camera keeps its default lens values, as before.
* Wireless power saving is enabled by default (15 minutes): choose another time, or **Disabled**, in **Gun Settings → Input / Output**.

---

## [7.0.0] - 2026-10-21

### Added

* **OpenFIRE ESP32 WebApp**, the new configuration tool: online from a computer browser, through the gun's USB cable or its paired dongle, or offline from the WebApp stored in the gun, over Wi-Fi (phones included) or USB networking. No program to install.
* **Three cameras, one firmware:** DFRobot SEN0158 / Wii Cam, PixArt PAJ7025R2 and the wide-angle PixArt PAJ7025R3, chosen in the WebApp. The firmware corrects the distortion of the R3's wide-angle lens.
* **Startup shortcuts**, held for about 2 seconds while switching on: **Trigger + A** prepares the gun for a firmware update, **B** starts the offline WebApp.
* **Startup mode** (mouse or gamepad) saved in the gun, and a **Wireless pedal** option to skip the pedal search when you do not use one.
* **IR camera test:** each emitter circle shows how large and bright the camera sees its light spot; an emitter that is not seen appears as a dashed circle with a red X. The gun's aim is drawn as a crosshair, and a legend explains every symbol and underlines the layout in use (Square or Diamond).
* **Calibration from the WebApp or the desktop App checks the IR emitters:** the crosshair is green when the camera sees all four emitters well, turns orange when one is weak and red when one is missing. A panel shows each emitter, a target shot is refused while an emitter is missing, and the window explains why. Six dots show the progress, a brief white flash on the crosshair confirms each accepted shot, a reminder asks you to stand centrally without rotating the gun, and a legend explains the colours.
* **Calibration from the gun:** the cursor traces a small circle on each target, so it is easy to spot. With an OLED display, the screen shows where the target is, the step (1/6 to 6/6) and, at the end, how to confirm or repeat.
* **DFRobot/Wii camera:** the IR test and the calibration check also read the brightness of the light spots.
* **Save and Send Settings** pulses while there are unsaved changes (WebApp and desktop App).
* **Analog stick: Invert X Axis and Invert Y Axis** in the **Button Mapping** tab (WebApp and desktop App), for sticks wired or mounted the other way round. They apply to the gamepad stick, the D-pad and the keyboard arrows, and to the stick test; both are off by default, so existing guns behave as before.
* **Hardware switches** for rumble, solenoid and rapid fire now work in the ready-made firmware: wire them to GND and assign their pins in **Board Layout**.
* **Normally closed (NC) inputs** in **Board Layout** (WebApp and desktop App, custom pins only): buttons, pedals and the rumble, solenoid and rapid fire switches can be read inverted, for devices such as the Blamcon Vyper loader. The **NC** boxes are unlocked by **Edit NC Inputs**, which appears with **View > Show Unsafe Settings** and is not saved; nothing is inverted by default, so existing guns behave as before. The inversion also applies to the startup shortcuts.
* **Output mode from pause mode:** the Simple Pause Menu has a new **Output Mode** submenu and, in Hotkey pause mode, Select + Up / Select + Down switch to the next or previous mode (Absolute Mouse, Gamepad right stick, Gamepad left stick), with no serial commands. The change lasts until the gun is switched off; the startup mode stays the one set in the WebApp.
* The **Web Flasher** can switch a gun running 7.0.0 into update mode by itself (the serial port changes once: select the new port and retry).
* **Project hub** linking the WebApp, the Web Flasher, the tools and the documentation. Each firmware version opens the WebApp made for it.

### Changed

* Refined IR tracking and faster recovery when some LEDs disappear from view. The Square layout supports a vertical rectangle or a wider one with the LEDs at the screen corners; recalibrate after moving the emitters.
* The pause menu also accepts the Up/Down directional buttons.
* The camera test and calibration screens (WebApp, desktop App and OLED) keep the real proportions of the camera image.
* One firmware file per board, with no separate camera or NoFS/Full files. A clean installation erases the whole flash and writes the same file.
* New configuration protocol and rewritten user documentation. A compatible desktop App for ESP32 7.x remains available on the Tools page.
* Custom layout files (**Export/Import Custom Layout...** in **Board Layout**) also keep the NC boxes and are checked when imported: a damaged or incomplete file is refused and nothing is changed. The WebApp and the desktop App use the same files.

### Fixed

* Hotkey pause mode: the Left/Right rumble and solenoid toggles now work when no hardware switch is fitted, as in the Simple Pause Menu, and are ignored when a hardware switch is fitted or the rumble/solenoid output is not mapped.
* After the first calibration started from the gun on a new or clean-installed board, the gun returns to normal operation as soon as you confirm the calibration. As before, this first calibration is saved automatically; calibrations started from pause mode must be saved separately.
* Serial command `M0x0` (and `M0x2`): an analog stick used as a gamepad stick goes back to the left stick, as at startup and with the pause menu. Before, after `M0x1L` it stayed on the right stick.
* Analog stick as keyboard arrows (ESP32): if you keep the stick tilted when leaving pause mode or when a serial command such as `M0` arrives, the arrow stays pressed. Before, it was lost until you brought the stick back to the centre.
* Gamepad D-pad buttons: if you switch between gamepad and mouse while holding a direction, that direction no longer comes back later by itself when you press another one.
* Wireless: the dongle could occasionally lose a button release, leaving the button pressed on the computer until the next change. Rarely, the wireless transmission of gun, pedal or dongle could also stop until a restart.
* Burst fire (serial command `M8x1`): each burst fires exactly three shots, with the set pause between them, and the solenoid always switches off at the end. Before, a fourth shot could start and the solenoid could stay on.
* Saving from pause mode: if saving fails, you can try again in the same pause. Before, the second try did nothing.
* Solenoid and rumble: if you press Start or Select while firing, the solenoid switches off and the rumble ends as usual. Before, they could stay on for as long as you held the buttons.
* Solenoid hardware switch: turning it off during a burst stops the burst. Before, one more shot could start while aiming off screen.
* Trigger: if you turn off the solenoid or rumble hardware switch, MAMEHOOKER starts or you enter pause mode while holding the trigger, the trigger no longer stays pressed on the computer afterwards.
* Solenoid temperature sensor: when the sensor reads too hot or reports a fault, the solenoid no longer fires at all, single shots and the first shot of a burst included. Before, single shots ignored the temperature. A burst stopped by the temperature also no longer resumes by itself once the solenoid cools down. The same now applies to the MAMEHOOKER solenoid commands: pulses stop at once, and the commands received while too hot are discarded.
* Solenoid: the solenoid no longer stays on if, while you hold the trigger, you aim off screen during a single shot, or if the firing mode is changed with an `M8` command during a shot.
* MAMEHOOKER rumble pulses with custom timings (`R1x0`/`R1x1`): the gun now gives all the requested pulses. Before, it stopped after the first one and ignored the following pulse commands.
* MAMEHOOKER: if you turn off the solenoid or rumble hardware switch during a game, the effects in progress (on or pulses) are cancelled and no longer resume by themselves when you turn it back on. The next command from the game works normally.
* Pause mode: if you turn rumble or solenoid on or off after saving, you can save again in the same pause. Before, the second save did nothing.
* Desktop App, **Button Mapping**: when you change the type of an output (mouse, keyboard, gamepad), the gun gets the output shown. Before, it could get a different one.

### Migration from 6.2.1

* A clean installation is recommended; note your settings first, then configure and calibrate again. Erasing removes all saved settings and profiles.
* Use the new WebApp or the compatible ESP32 desktop App; earlier configuration Apps do not work with the new protocol. Game outputs and MAMEHOOKER commands are unchanged.
* Use lightgun, dongle and pedal firmware from the same release. While the gun runs the offline WebApp (B held at startup), its USB serial port is not available.
* Layout files exported with 6.2.1 cannot be imported: note your pins before updating, set them again and export a new file.
* If the temperature sensor pin is assigned but no TMP36 is fitted, the solenoid does not fire (the WebApp shows **Temperature: FAULT**). The default layouts of the ESP32-S3 DevKitC-1 and the Waveshare ESP32-S3 Pico assign this pin: without the sensor, enable **Use Custom Pins** in **Board Layout** and set **Temperature Sensor** to **Unmapped**.

---

## [6.2.1] - 2026-06-30

### Added
* **Persistent COM Port Assignment (USB Serial Number):** Added a unique USB Serial Number to the lightgun's ESP32 board USB descriptor. This ensures Windows always assigns the same COM port to the same lightgun, regardless of which USB port or USB dongle is used.

---

<a id="versione-italiana"></a>

<p align="center">
  <a href="#english-version"><img src="docs/img/gb.png" width="20" alt="English"> English Version</a> &nbsp;•&nbsp; <a href="#versione-italiana"><img src="docs/img/it.png" width="20" alt="Italiano"> Versione Italiana</a>
</p>

# CRONOLOGIA MODIFICHE

Tutte le modifiche rilevanti apportate a questo progetto saranno documentate in questo file.

## [Non rilasciato]
### Aggiunte
### Modifiche
### Correzioni
### Modifiche Incompatibili

---

## [7.2.1] - 2026-12-24

### Modifiche

* **Vite e munizioni sul display della pistola (programmi di force feedback come MAMEHOOKER):** i contatori ora vengono preparati in memoria e al display OLED si mandano solo le parti che cambiano, un po' alla volta fra due letture della telecamera. L'aggiornamento del display non trattiene più la mira.
* **Meno traffico radio in modalità gamepad:** giocando tramite il dongle a mira ferma, la pistola non invia più di continuo la stessa posizione, come già succede in modalità mouse. Pulsanti e stick partono sempre subito, anche a mira ferma. Con il cavo USB non cambia nulla.
* Libreria aggiornata: LovyanGFX 1.3.2 (lightgun, dongle, scope e Scope Dongle).

### Correzioni

* **Programmi di force feedback (MAMEHOOKER e simili):**
  * Un comando che arriva alla pistola in due pezzi ora viene ricomposto. Prima poteva andare perso o essere letto con un numero sbagliato: un rinculo o una vibrazione che non partiva o non si fermava, oppure vite, munizioni e colori dei LED sbagliati.
  * Rinculo e vibrazione richiesti prima o durante la pausa non partono più da soli quando torni al gioco. I LED riprendono il colore del gioco.
  * Le impostazioni cambiate da un gioco con `M6`, `M8` e `XI` (solo vibrazione, autofire, intervallo dell'autofire) ora valgono fino alla fine di quel gioco: poi tornano le tue. Se salvi durante un gioco, vengono salvate le tue impostazioni, non quelle del gioco. Quello che cambi tu dal menu di pausa resta.
  * Cambiare modalità con `M6` durante un rinculo non lo fa più ripartire.
  * Il comando di fine `E` viene riconosciuto anche se è seguito da `;`, `,` o `|`.
  * I tempi degli impulsi dei LED (`R2`, `R3` e `R4`) ora vengono applicati; prima erano ignorati.
* **Scope che non si ricollegava dopo lo standby:** dopo il risveglio insieme alla pistola, lo scope poteva restare su `SEARCH P1` finché non veniva spento e riacceso. Ora ritrova il suo Scope Dongle.
* **Standby wireless in modalità gamepad:** a batteria la pistola ora va in standby anche in modalità gamepad, quando non la usi. Prima la posizione inviata di continuo la teneva sveglia.
* **Standby wireless con la telecamera che non risponde:** il testo di errore inviato ogni pochi secondi non tiene più sveglia la pistola. La WebApp e l'App desktop mostrano ancora l'errore della telecamera; il testo resta solo nel firmware di debug (`DEBUG_SERIAL`).

### Aggiornamento dalla 7.2.0

* Basta un aggiornamento normale: impostazioni, pin e profili di calibrazione vengono mantenuti, e non serve calibrare di nuovo.
* Aggiorna la lightgun e, se ce l'hai, lo scope: le correzioni sono in questi due. Nel dongle e nello Scope Dongle cambia solo la libreria del display, nel pedale solo il numero di versione. Usa comunque la stessa release su tutti i tuoi dispositivi.
* I file di configurazione dei tuoi giochi (ini) non cambiano.
* Se arrivi dalla 7.1.2 o da una versione precedente, segui anche [Aggiornamento dalla 7.1.2](#aggiornamento-dalla-712) della 7.2.0.

---

## [7.2.0] - 2026-12-16

### Aggiunte

* **Mirino video (nuovo):** un piccolo display rotondo opzionale montato sulla pistola come mirino. Mostra il gioco ingrandito intorno al punto in cui miri, come un vero cannocchiale, e tiene l'immagine dritta quando inclini la pistola. Si collega alla pistola con quattro fili (5V, GND, TX e RX), mostra lo stesso numero del giocatore della pistola, e va in standby e si risveglia con la pistola. Funziona sia con la pistola sul cavo USB sia tramite il dongle. Fino a quattro mirini, uno per giocatore. Vedi [Scope](scope/README.md#versione-italiana).
* **Scope Dongle (nuovo):** inserito nel computer, manda il video del gioco al mirino senza fili; mirino e Scope Dongle si abbinano da soli. Serve uno Scope Dongle per ogni mirino. Può essere una LILYGO T-Dongle-C5 già pronta oppure una Waveshare ESP32-C5-Zero. Vedi [Scope Dongle](scope_dongle/README.md#versione-italiana).
* **OpenFIRE Scope Daemon (nuovo):** il programma gratuito per PC, per Windows, Linux e macOS, che manda il video del gioco ai mirini tramite gli Scope Dongle. Scaricalo ed eseguilo: [ultima release](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest).
* **Pin del mirino sulla lightgun (WebApp):** due nuovi pin in **Layout Scheda**, **UART TX SCOPE** e **UART RX SCOPE**, per collegare il mirino. Attraverso questi la pistola comunica al mirino il numero del giocatore, quanto è inclinata, e quando va in standby. Vedi [Mirino video](lightgun/src/README.md#mirino-video).

### Modifiche

* **Più spazio in flash per il lightgun su schede da 4 MB (Waveshare ESP32-S3 Zero N4R2):** nuova tabella delle partizioni `gun_OF_4MB.csv` con un solo spazio per l'applicazione da 3,25 MB invece di due da 1,63 MB; il secondo non veniva mai usato, perché il firmware non si aggiorna via radio (OTA). LittleFS (impostazioni e profili di calibrazione), NVS e coredump restano nella stessa posizione e con la stessa dimensione, quindi aggiornando da una 7.1.x non si perde nulla. Il firmware in sé non cambia. Dongle e pedale da 4 MB restano su `default_OF_4MB.csv`.
* **Piattaforma aggiornata (lightgun, dongle e pedale su ESP32-S3):** core Arduino per ESP32 4.0.0 (ESP-IDF 6.1.1, pioarduino 61.04.00) invece della 3.3.13 (ESP-IDF 5.5.6). Il firmware del lightgun cresce di circa 80 KB, soprattutto per le nuove librerie di crittografia e Wi-Fi di ESP-IDF 6: per questo il lightgun dello Zero N4R2 ha bisogno della nuova tabella delle partizioni qui sopra.
* Librerie aggiornate: Adafruit TinyUSB 3.8.3 (lightgun, dongle e pedale), LovyanGFX 1.3.1 (lightgun e dongle), Adafruit GFX 2.0.1, Adafruit SSD1306 2.5.18 e Adafruit NeoPixel 1.16.0 (lightgun) e arduino-pico 6.5.0 (schede RP2040).

### Correzioni

* **Risparmio energetico del pedale più robusto:** il pedale ora controlla che il sonno leggero parta davvero e, se non può partire, si sveglia come già fa la pistola; fra un sonno e l'altro lascia girare i task idle del sistema. Nell'uso normale non cambia nulla.
* **Diagnostica radio sul display della pistola (`DEBUG_WIFI_ESPNOW`, solo firmware di debug):** l'ultimo valore RSSI non mostra più `--` per un istante quando arriva un pacchetto proprio mentre la riga viene aggiornata.

### Aggiornamento dalla 7.1.2

* Basta un aggiornamento normale: impostazioni, pin e profili di calibrazione vengono mantenuti, e non serve calibrare di nuovo.
* Aggiorna lightgun, dongle e pedale: in questa release cambiano tutti e tre i firmware. Usa firmware di questa stessa release per lightgun, dongle, pedale, scope e Scope Dongle.
* **Aggiungere un mirino:** segui la guida [Scope](scope/README.md#versione-italiana). Nella WebApp assegna due pin liberi a **UART TX SCOPE** e **UART RX SCOPE**, e incrocia TX e RX tra il mirino e la pistola (TX su RX, RX su TX). Senza mirino non cambia nulla.
* Se arrivi dalla 7.1.1 o da una versione precedente, segui anche [Aggiornamento dalla 7.1.1](#aggiornamento-dalla-711) della 7.1.2.

---

## [7.1.2] - 2026-11-19

### Aggiunte

* **Prova puntamento (WebApp e App desktop):** un nuovo pulsante **Apri Prova puntamento...** in **Gun Tests**, accanto ad **Apri Tester telecamera IR...**, apre una griglia a schermo intero con nove bersagli per controllare insieme la mira, i pulsanti e il rinculo. Il mirino segue la mira del profilo corrente e diventa arancione quando si vedono solo due o tre emettitori; il grilletto lascia un segno che svanisce e aziona il solenoide, oppure il rumble, se attivo, quando il solenoide è disattivato; gli altri pulsanti mostrano il loro nome. **H** nasconde la riga dei tasti, **F** disattiva e riattiva il rinculo, **Esc** chiude. In modalità di test il firmware della lightgun ora invia anche i pulsanti e segnala quando la mira non è stata aggiornata in quel fotogramma, così la prova mostra *Puntamento non disponibile* invece di una posizione vecchia: il tester della telecamera IR e la calibrazione non cambiano. I pulsanti e *Puntamento non disponibile* richiedono il firmware della lightgun 7.1.2. Vedi [Modalità di Test](lightgun/src/README.md#modalità-di-test-italiano).
* **Misura polling rate (WebApp e App desktop):** misura quanto spesso la pistola invia davvero la mira al computer, prima di collegarla all'App: nella WebApp con **Misura polling rate** nella barra dei menù (anche nella pagina iniziale della WebApp pubblicata; non nella pagina contenuta nella pistola, dove il browser non vede ogni report: quella pagina ora ha anche **Disconnetti**, che la lascia scollegata fino a **Connetti**), nell'App desktop con il pulsante accanto alla Porta COM; entrambi sono disabilitati mentre una pistola è connessa. Con la pistola non collegata all'App e in uscita mouse, continua a muoverla dentro il test: mostra la frequenza attuale, la media degli ultimi 3 s di movimento, massimo e minimo degli ultimi 10 s e un grafico che avanza solo mentre la pistola si muove. La media e la linea del grafico sono verdi da 180 Hz, arancioni da 60 Hz e rosse sotto; il valore atteso è circa 209 Hz, la frequenza della camera, sia con il cavo USB sia con il dongle. Alla pistola non viene inviato nulla e il firmware non cambia. Su Windows l'App desktop legge ogni report con Raw Input; su Linux e macOS può misurare meno. Vedi [Manuale Operativo](lightgun/src/README.md#manuale-operativo-italiano).
* **Potenza di trasmissione wireless della lightgun (WebApp e App desktop):** in **Impostazioni Gun → Input / Output**, visibile con **Visualizza > Mostra Impostazioni Non Sicure**, scegli la potenza con cui la pistola trasmette al dongle e al pedale: uno dei livelli che la radio dell'ESP32-S3 usa davvero, da 2 a 20 dBm; il predefinito, 16,5 dBm, è la potenza usata finora. Vale dal prossimo avvio della pistola. Vedi [Manuale Operativo](lightgun/src/README.md#telecamera-display-e-impostazioni-di-avvio).
* **Diagnostica radio per sviluppatori:** compilando la lightgun o il dongle con `-D DEBUG_WIFI_ESPNOW` nel `platformio.ini`, il display mostra i contatori della radio: datagrammi inviati, persi e ricevuti, errori di trasmissione e di ricezione, e il segnale dell'altro dispositivo. Nel firmware rilasciato è disattivata.

### Modifiche

* **Scelta automatica del canale del dongle migliorata:** all'avvio il dongle ora misura quanto a lungo ogni canale è davvero occupato, dalla lunghezza e dalla velocità di ogni frame (anche quelli di controllo e quelli danneggiati), quanto è forte quel traffico e il rumore di fondo della radio, in tre passate da 250 ms per canale distribuite su circa 10 s, invece di contare i frame. Tre scansioni Wi-Fi vengono mediate per ogni rete, così una rete persa da una scansione o un segnale che varia pesano meno. Ogni sorgente di interferenza viene pesata in base alla sua distanza in canali, come la vede davvero un ricevitore da 20 MHz: stare a uno o due canali da una rete trafficata, dove nessuno dei due sente l'altro e i frame collidono, ora conta più che condividere il canale di quella rete, dove ci si dà il turno. Le reti a 40 MHz vengono contate su entrambe le metà della loro banda, e i beacon e i dati di una rete nota sentiti su un canale vicino vengono contati solo sul suo canale reale. Il traffico resta separato per ogni forza del segnale, a passi di 1 dBm come la fornisce la radio, così tanto traffico debole non può più nascondere un po' di traffico forte. Ogni passata parte da un canale diverso, così lo stesso canale viene ascoltato a intervalli che cambiano. Senza reti intorno il dongle resta sul canale 11, come con il canale fisso. La ricerca ora dura circa 17 s invece di circa 14 s: i pochi secondi in più rendono la scelta più affidabile, mentre una ricerca più lunga aggiungerebbe poco. Nessuna impostazione Wi-Fi viene più scritta in flash.
* **Nuovi pin del display sul dongle Waveshare ESP32-S3 Zero:** il display ora usa sei pin uno accanto all'altro, vicino a VCC e GND: SCL su GPIO 1, SDA su GPIO 2, RES su GPIO 3, DC su GPIO 4, CS su GPIO 5 e BLK su GPIO 6 (fino alla 7.1.1: SDA GPIO 4, SCL GPIO 5, CS GPIO 6, DC GPIO 7, RES GPIO 8, BLK GPIO 9). Un dongle cablato per la 7.1.1 va ricablato, vedi [Aggiornamento dalla 7.1.1](#aggiornamento-dalla-711). Lo schema precedente resta come `DONGLE-esp32-s3-zero_V_7_1_1.svg`. Le altre schede dongle non cambiano.
* **Logo a colori nella schermata principale del dongle:** il logo nella schermata principale del display del dongle ora è a colori, come quello mostrato all'avvio, invece che solo rosso.
* Piattaforma e librerie aggiornate: core Arduino per ESP32 3.3.13 (ESP-IDF 5.5.6) e Adafruit TinyUSB 3.8.0 (lightgun, dongle e pedale), LovyanGFX 1.3.0 (lightgun e dongle), Adafruit GFX 1.13.0 (lightgun) e arduino-pico 6.4.0 (schede RP2040).

### Correzioni

* **I dati dal computer tramite il dongle non restano più indietro:** quando la coda radio era piena, una parte dei dati inviati dall'App desktop o da MAMEHooker a una pistola wireless poteva restare in attesa fino ai dati successivi del computer. Ora il resto viene inviato appena c'è spazio.
* **Tastiera e gamepad tramite il dongle:** con il pacchetto wireless unificato, anche i report di tastiera e gamepad inviano ora insieme lo stato intero di mouse, tastiera e gamepad, come già faceva il mouse.
* **I pacchetti wireless danneggiati vengono scartati:** un pacchetto corrotto o estraneo ora viene eliminato prima di essere decodificato, invece di scrivere oltre la sua fine. I pacchetti validi si decodificano esattamente come prima. Vale per lightgun, dongle e pedale.
* **I tasti non restano più premuti tramite il dongle:** con la mira ferma o fuori dallo schermo, dopo ogni cambio di tasti, gamepad o pulsanti del mouse la pistola ora rinvia lo stato intero alcune volte, da 12 ms fino a circa 170 ms dopo, così un rilascio perso per un'interferenza radio non lascia più un tasto premuto sul computer. Il dongle passa al computer solo ciò che cambia, quindi lì le copie non cambiano nulla.
* **Canali 12 e 13 su dongle e pedale:** il driver della radio parte in modalità world safe, in cui i canali 12 e 13 sono solo ascoltati, e teneva il paese salvato in flash, quindi poter usare quei canali dipendeva dalla storia della scheda. Il paese (Italia, canali 1-13) ora viene impostato sul dongle, anche prima della ricerca del canale, e sul pedale, come già avveniva sulla pistola: il dongle può cercare e scegliere 12 e 13, e il pedale può seguire una pistola su quei canali. Paese e numero di canali si possono cambiare in compilazione con `-D OPENFIRE_WIFI_COUNTRY=\"XX\"` e `-D OPENFIRE_WIFI_COUNTRY_CHANNELS=N`.

### Aggiornamento dalla 7.1.1

* Basta un aggiornamento normale: impostazioni, pin e profili di calibrazione vengono mantenuti, e non serve calibrare di nuovo. La potenza di trasmissione wireless parte da 16,5 dBm, la potenza usata finora.
* Aggiorna lightgun, dongle e pedale: in questa release cambiano tutti e tre i firmware.
* **Dongle Waveshare ESP32-S3 Zero con display:** prima di aggiornare sposta i fili del display sui nuovi pin, come nel [nuovo schema](dongle/docs/board_scheme/DONGLE-esp32-s3-zero.svg): SCL GPIO 1, SDA GPIO 2, RES GPIO 3, DC GPIO 4, CS GPIO 5, BLK GPIO 6; VCC e GND non cambiano. Con il vecchio cablaggio il display resta spento, mentre il dongle funziona comunque. Senza display non cambia nulla.
* All'avvio il dongle ora impiega circa 20 secondi prima di attendere una pistola (circa 17 s di ricerca del canale, più 3 s di logo con il display): attendilo prima di accendere il pedale e la pistola.
* Se arrivi dalla 7.1.0 o dalla 7.0.0, segui anche [Aggiornamento dalla 7.1.0](#aggiornamento-dalla-710) della 7.1.1 e [Aggiornamento dalla 7.0.0](#aggiornamento-dalla-700) della 7.1.0.

---

## [7.1.1] - 2026-11-07

### Aggiunte

* **Calibrazione tollerante (WebApp):** una nuova opzione **Calibrazione tollerante** sotto i pulsanti *Calibra profilo* della scheda **Profili di calibrazione**, per chi non può allontanarsi abbastanza per la calibrazione standard. I due tiri al centro richiedono ancora tutti e quattro gli emettitori; ai bordi bastano due emettitori in vista, agli angoli anche meno: un angolo con meno di due emettitori rende grigio il mirino, si può saltare e non entra nel calcolo. Gli emettitori fuori vista vengono ricostruiti dall'ultima forma completa. Ai bordi, con almeno due emettitori in vista, un tiro viene comunque rifiutato quando la pistola è troppo ruotata, quando la mira è ancora lontana dal bersaglio o quando la posizione non è ancora stata aggiornata (`HOLD AIM STEADY` sul display OLED); un tiro a un angolo non viene mai rifiutato: se questi controlli non sono superati, quell'angolo non entra nel calcolo. Quando la telecamera vede almeno due emettitori anche agli angoli, il risultato è di solito molto vicino alla calibrazione standard; se i dati non bastano la verifica mostra *Calibrazione non completata* e A o B la ripetono. L'opzione è disattivata a ogni apertura della WebApp e la calibrazione dalla pistola resta standard. Richiede il firmware della lightgun 7.1.1: con uno precedente la calibrazione resta standard. Vedi [Calibrazione tollerante](lightgun/src/README.md#calibrazione-tollerante-italiano).

### Modifiche

* **Tempi del solenoide più lunghi nella WebApp:** in **Impostazioni Gun** il **Solenoid Autofire Wait Time** arriva ora a 9999 ms e il **Solenoid ON Length** a 500 ms, invece di 99 ms. I solenoidi arcade pesanti, come quelli a 24 V di *Time Crisis 4*, hanno bisogno di più tempo per la corsa di ritorno: con 99 ms il rinculo a ripetizione diventava un ronzio debole invece di colpi distinti. Un valore sopra 99 ms già salvato nella pistola non viene più abbassato a 99 quando la WebApp carica le impostazioni. Il firmware non cambia.

### Correzioni

* **Mira più precisa con la telecamera PAJ7025R3 quando gli emettitori escono dalla vista:** quando la telecamera ne vede solo due o tre, per esempio da vicino o mirando ai bordi dello schermo, quelli nascosti vengono ora ricostruiti tenendo conto della lente della telecamera. Con la lente grandangolare della PAJ7025R3 potevano finire lontano dalla loro posizione reale: vicino ai bordi il puntatore si spostava dal bersaglio, e la calibrazione tollerante poteva rifiutare i tiri ai bordi per una rotazione che non c'era. Con tutti e quattro gli emettitori in vista non cambia nulla; con la telecamera DFRobot la differenza è minima e la PAJ7025R2 non cambia.

### Aggiornamento dalla 7.1.0

* Basta un aggiornamento normale: impostazioni, pin e profili di calibrazione vengono mantenuti, e non serve calibrare di nuovo.
* Cambia solo il firmware della lightgun: i firmware di dongle e pedale sono uguali alla 7.1.0, a parte il numero di versione.
* Se arrivi dalla 7.0.0, segui anche [Aggiornamento dalla 7.0.0](#aggiornamento-dalla-700) della 7.1.0.

---

## [7.1.0] - 2026-11-07

### Aggiunte

* **Calibrazione con i quattro angoli:** la calibrazione dalla WebApp, dall'App desktop o dalla pistola usa ora dieci bersagli: centro, i quattro bordi, i quattro angoli e di nuovo centro. Gli angoli misurano come sono disposti gli emettitori attorno allo schermo e correggono piccole differenze nel loro posizionamento. Ogni tiro serve ad affinare il risultato, così un singolo tiro impreciso o una telecamera montata un po' storta pesano molto meno, e la mira è più precisa su tutto lo schermo, angoli compresi. Con un display OLED i passi vanno da 1/10 a 10/10 e gli angoli mostrano `CORNER`; nella WebApp dieci pallini mostrano l'avanzamento e il bersaglio scorre fino al punto successivo.
* **Correzione parallasse (telecamera sotto il mirino):** una nuova impostazione in **Impostazioni Gun → Modello TELECAMERA**, dietro **Sblocca modifica TELECAMERA**. Con la telecamera montata più in basso del mirino, mantiene la mira sul bersaglio quando giochi più vicino o più lontano dallo schermo rispetto a dove hai calibrato. Lasciala a **0** (predefinito) se la telecamera è sulla linea del mirino; dopo averla cambiata, calibra una volta ogni profilo.
* **Affinamento della lente della telecamera:** in **Impostazioni Gun → Modello TELECAMERA**, dietro **Sblocca modifica TELECAMERA**, **Affina lente...** apre una finestra a schermo intero che ti guida in tre passi, ognuno con una sola indicazione: colora lo schermo finché ogni quadrato è verde, porta il mirino bianco nei cerchi gialli (o avvicinati / allontanati quando richiesto), poi ruota la pistola sul suo asse (come per girare una chiave) verso ciascun lato e, tenendola così, muovi lentamente il mirino finché quel lato del quadrante è verde. Quando tutto è verde la raccolta finisce da sola. La WebApp calcola poi i valori della lente della tua telecamera (K1, poi K2 e il rapporto focale: solo quelli che i dati determinano davvero) e li mostra in un'unica schermata, accanto a quelli attuali: quando non migliorano in modo sicuro quelli attuali consiglia di tenere quelli attuali (**Tieni attuali**), così non serve ricalibrare i profili, ma con **Applica** puoi usarli lo stesso; quando non trova una modifica affidabile lo dice e tiene i valori attuali; se il calcolo non riesce al loro posto compare **ERRORE**. I valori appartengono alla telecamera montata nella pistola, non a un profilo: scegliendo un altro modello di telecamera tornano i suoi valori predefiniti, e lo stesso fa **Valori predefiniti**. Utile soprattutto con la grandangolare PAJ7025R3. Va fatto **prima** di calibrare: poi salva e calibra di nuovo ogni profilo.
* **Risparmio energetico wireless della lightgun:** quando la pistola funziona a batteria e gioca tramite il dongle, entra in standby dopo il periodo di inattività scelto, per esempio quando la appoggi. Scegli il tempo in **Impostazioni Gun → Input / Output → Risparmio energetico wireless, standby dopo:** (**Disabilitato**, 5, 15, 30 o 60 minuti; predefinito 15). In standby la radio e il display OLED sono spenti e il LED della scheda lampeggia debolmente in ambra ogni pochi secondi. Premi il grilletto per riprendere, sempre associata allo stesso dongle: la pressione di risveglio non viene inviata come sparo. Se il dongle non risponde più (computer spento, dongle riavviato), la pistola riparte come all'accensione.
* **Risparmio energetico del pedale wireless:** se resta acceso, il pedale spegne la radio dopo 15 minuti senza pressioni (LED del giocatore lampeggiante) e si risveglia con una pressione, sempre associato alla stessa pistola. Se nessuna pistola si associa entro 5 minuti, smette di cercare (LED 1 e 4 lampeggianti) e una pressione lo riavvia. Il pedale funziona inoltre a 80 MHz per consumare meno batteria.
* **La calibrazione rifiuta il tiro quando la pistola è troppo ruotata** attorno alla canna (oltre circa 15 gradi con uno schermo 16:9, 18 con 4:3): la finestra della WebApp spiega il motivo e il display OLED mostra `HOLD GUN UPRIGHT`. Nella calibrazione avviata dalla pistola, ora un tiro su un bersaglio viene rifiutato anche finché la telecamera non vede tutti e quattro gli emettitori (`LED NOT SEEN` sul display OLED).
* **Interruttori Rumble, Solenoide e Autofire in Gun Tests:** la scheda **Gun Tests** della WebApp ora mostra i tre interruttori fisici accanto ai pulsanti: verde se acceso, grigio se spento, tratteggiato se non ha un pin assegnato. Tengono conto dell'impostazione **NC** come i pulsanti. Il riquadro dello Stick Analogico ora è quadrato e alto quanto i pulsanti, con la temperatura sotto. Lo stato degli interruttori richiede il firmware 7.1.0 della lightgun: con uno precedente gli interruttori appaiono tratteggiati.

### Modifiche

* **L'assistente di allineamento degli emettitori IR si adatta alla distanza di gioco:** scegli la distanza a passi di 10 cm fino a 10 m, oppure premi **Imposta distanza minima ideale** per trovare la più vicina con un buon margine di movimento. Le posizioni Square e le loro quote in centimetri seguono la distanza, privilegiando prima la precisione di mira e poi la visibilità dei LED, e allontanandoti i LED non si avvicinano mai fra loro. Verde, arancione e rosso indicano quanta libertà di movimento hai; se sei troppo vicino l'assistente mostra la prima posizione utilizzabile più indietro. **Forza posizione legacy** riporta il rapporto base/altezza fisso di 0,711 per Square e il centro dei lati per Diamond. Vedi [Configurazione degli emettitori IR](lightgun/src/README.md#configurazione-emettitori-ir-italiano).
* **Tracciamento più stabile quando alcuni emettitori escono dalla vista:** quando la telecamera vede solo due o tre emettitori, per esempio vicino ai bordi dello schermo, quelli mancanti vengono ricostruiti dall'ultima forma completa, tenendo conto della prospettiva, per un puntatore più stabile e preciso.
* **Anche il layout Diamond usa ora il tracciamento affinato** del layout Square.
* Il layout Square tiene conto della lente della telecamera per la forma reale del rettangolo degli emettitori, e il filtro anti-tremolio si adatta alla lente grandangolare della PAJ7025R3.
* Il manuale riporta la distanza minima di calibrazione per ogni telecamera e dimensione dello schermo ([Come calibrare](lightgun/src/README.md#come-calibrare-italiano)).
* Librerie aggiornate: LovyanGFX 1.2.36 (lightgun e dongle) e arduino-pico 6.3.1 (schede RP2040).

### Aggiornamento dalla 7.0.0

* Basta un aggiornamento normale: impostazioni, pin e profili di calibrazione vengono mantenuti. Calibra di nuovo ogni profilo per avere l'affinamento con gli angoli e, se la usi, la correzione parallasse.
* **Lightgun su scheda da 4 MB (Waveshare ESP32-S3 Zero N4R2):** questa versione cambia le partizioni della flash, quindi fai un'installazione pulita: impostazioni, pin e profili di calibrazione tornano ai valori predefiniti. Annotali prima di aggiornare. Dongle e pedale da 4 MB non sono interessati.
* Usa firmware di lightgun, dongle e pedale della stessa release.
* L'affinamento della lente è facoltativo: senza, ogni telecamera mantiene i suoi valori predefiniti della lente, come prima.
* Il risparmio energetico wireless è attivo per impostazione predefinita (15 minuti): scegli un altro tempo, o **Disabilitato**, in **Impostazioni Gun → Input / Output**.

---

## [7.0.0] - 2026-10-21

### Aggiunte

* **WebApp OpenFIRE ESP32**, il nuovo strumento di configurazione: online dal browser di un computer, tramite il cavo USB della pistola o il suo dongle associato, oppure offline con la WebApp contenuta nella pistola, via Wi-Fi (anche da telefono) o rete USB. Nessun programma da installare.
* **Tre telecamere, un solo firmware:** DFRobot SEN0158 / Wii Cam, PixArt PAJ7025R2 e PixArt PAJ7025R3 grandangolare, da scegliere nella WebApp. Il firmware corregge la distorsione dell'ottica grandangolare della R3.
* **Scorciatoie all'accensione**, da tenere premute per circa 2 secondi: **Grilletto + A** prepara la pistola all'aggiornamento del firmware, **B** avvia la WebApp offline.
* **Modalità all'avvio** (mouse o gamepad) salvata nella pistola, e opzione **Pedale wireless** per saltare la ricerca del pedale quando non lo usi.
* **Test della telecamera IR:** ogni cerchio degli emettitori mostra quanto è grande e luminosa la macchia di luce vista dalla telecamera; un emettitore non rilevato appare come un cerchio tratteggiato con una X rossa. Il puntamento della pistola è disegnato come un mirino e una legenda spiega ogni simbolo e sottolinea il layout in uso (Square o Diamond).
* **La calibrazione dalla WebApp o dall'App desktop controlla gli emettitori IR:** il mirino è verde quando la telecamera vede bene tutti e quattro gli emettitori, diventa arancione se uno è debole e rosso se ne manca uno. Un riquadro mostra ogni emettitore, il tiro su un bersaglio viene rifiutato finché manca un emettitore e la finestra spiega il motivo. Sei pallini mostrano l'avanzamento, un breve lampo bianco sul mirino conferma ogni tiro accettato, un promemoria ricorda di stare al centro senza ruotare la pistola e una legenda spiega i colori.
* **Calibrazione dalla pistola:** il cursore descrive un piccolo cerchio su ogni bersaglio, così si individua subito. Con un display OLED lo schermo mostra dove si trova il bersaglio, il passo (da 1/6 a 6/6) e, alla fine, come confermare o ripetere.
* **Telecamera DFRobot/Wii:** il test IR e il controllo della calibrazione leggono anche la luminosità delle macchie di luce.
* **Salva e invia impostazioni** pulsa finché ci sono modifiche non salvate (WebApp e App desktop).
* **Stick analogico: Inverti asse X e Inverti asse Y** nella scheda **Mappatura Pulsanti** (WebApp e App desktop), per stick collegati o montati al contrario. Valgono per lo stick del gamepad, il D-pad e le frecce della tastiera, e anche per il test dello stick; sono disattivate di default, quindi le pistole esistenti funzionano come prima.
* Gli **interruttori fisici** per rumble, solenoide e fuoco rapido ora funzionano nel firmware pronto da scaricare: collegali a GND e assegna i loro pin in **Layout Scheda**.
* **Ingressi normalmente chiusi (NC)** in **Layout Scheda** (WebApp e App desktop, solo con i pin personalizzati): pulsanti, pedali e gli interruttori di rumble, solenoide e fuoco rapido possono essere letti invertiti, per dispositivi come il caricatore della Blamcon Vyper. Le caselle **NC** si sbloccano con **Modifica ingressi NC**, che compare con **Visualizza > Mostra Impostazioni Non Sicure** e non viene salvata; per impostazione predefinita nessun ingresso è invertito, quindi le pistole esistenti si comportano come prima. L'inversione vale anche per le scorciatoie all'avvio.
* **Cambio della modalità di uscita (mouse/gamepad) dalla pausa:** il Menu di Pausa Semplificato ha il nuovo sottomenu **Output Mode** e, nella modalità pausa Hotkey, Select + Su / Select + Giù passano alla modalità successiva o precedente (Mouse assoluto, Gamepad stick destro, Gamepad stick sinistro), senza comandi seriali. Il cambio dura fino allo spegnimento; la modalità all'avvio resta quella impostata nella WebApp.
* Il **Web Flasher** può portare da solo in modalità aggiornamento una pistola con la 7.0.0 (la porta seriale cambia una volta: seleziona la nuova porta e riprova).
* **Portale del progetto** con WebApp, Web Flasher, strumenti e documentazione. Ogni versione del firmware apre la WebApp della stessa versione.

### Modifiche

* Tracciamento IR affinato e recupero più rapido quando alcuni LED escono dal campo visivo. Il layout Square accetta un rettangolo verticale o uno più largo con i LED agli angoli dello schermo; ricalibra dopo aver spostato gli emettitori.
* Il menu di pausa accetta anche i tasti direzionali Su/Giù.
* Le schermate di test della telecamera e di calibrazione (WebApp, App desktop e OLED) mantengono le proporzioni reali dell'immagine della telecamera.
* Un solo file firmware per scheda, senza file separati per telecamera o NoFS/Full. L'installazione pulita cancella l'intera flash e scrive lo stesso file.
* Nuovo protocollo di configurazione e documentazione utente riscritta. Nella pagina Tools resta disponibile un'App desktop compatibile con ESP32 7.x.
* I file di layout personalizzato (**Esporta/Importa layout personalizzato...** in **Layout Scheda**) conservano anche le caselle NC e vengono controllati all'importazione: un file danneggiato o incompleto viene rifiutato e non viene cambiato nulla. La WebApp e l'App desktop usano gli stessi file.

### Correzioni

* Modalità pausa Hotkey: i comandi Sinistra/Destra per attivare/disattivare rumble e solenoide ora funzionano quando non è montato un interruttore fisico, come nel Menu di Pausa Semplificato, e vengono ignorati se l'interruttore fisico è montato o se l'uscita rumble/solenoide non è mappata.
* Dopo la prima calibrazione avviata dalla pistola su una scheda nuova o dopo un'installazione pulita, la pistola torna al funzionamento normale appena confermi la calibrazione. Come in precedenza, questa prima calibrazione viene salvata automaticamente; quelle avviate dalla pausa vanno salvate separatamente.
* Comando seriale `M0x0` (e `M0x2`): uno stick analogico usato come stick del gamepad torna sullo stick sinistro, come all'avvio e con il menu di pausa. Prima, dopo `M0x1L`, restava sullo stick destro.
* Stick analogico come frecce della tastiera (ESP32): se tieni lo stick inclinato uscendo dalla pausa o quando arriva un comando seriale come `M0`, la freccia resta premuta. Prima si perdeva finché non riportavi lo stick al centro.
* Pulsanti del D-pad del gamepad: se passi tra gamepad e mouse mentre tieni premuta una direzione, quella direzione non ricompare più da sola quando ne premi un'altra.
* Wireless: il dongle poteva a volte perdere il rilascio di un pulsante, lasciandolo premuto sul computer fino al cambio successivo. Raramente la trasmissione wireless di pistola, pedale o dongle poteva anche fermarsi fino al riavvio.
* Fuoco a raffica (comando seriale `M8x1`): ogni raffica spara esattamente tre colpi, con la pausa impostata tra uno e l'altro, e il solenoide si spegne sempre alla fine. Prima poteva partire un quarto colpo e il solenoide poteva restare acceso.
* Salvataggio dalla pausa: se il salvataggio non riesce, puoi riprovare nella stessa pausa. Prima il secondo tentativo non faceva nulla.
* Solenoide e vibrazione: se premi Start o Select mentre spari, il solenoide si spegne e la vibrazione finisce normalmente. Prima potevano restare accesi finché tenevi premuti i tasti.
* Interruttore fisico del solenoide: spegnerlo durante una raffica la interrompe. Prima poteva partire un altro colpo puntando fuori dallo schermo.
* Grilletto: se spegni l'interruttore fisico del solenoide o della vibrazione, si avvia MAMEHOOKER o entri in pausa mentre tieni premuto il grilletto, il grilletto non resta più premuto sul computer.
* Sensore di temperatura del solenoide: quando il sensore rileva una temperatura troppo alta o segnala un guasto, il solenoide non scatta più, compresi i colpi singoli e il primo colpo di una raffica. Prima i colpi singoli ignoravano la temperatura. Inoltre una raffica fermata dalla temperatura non riparte più da sola quando il solenoide si raffredda. Lo stesso vale ora per i comandi del solenoide di MAMEHOOKER: gli impulsi si fermano subito e i comandi ricevuti mentre è troppo caldo vengono scartati.
* Solenoide: il solenoide non resta più acceso se, tenendo premuto il grilletto, esci dallo schermo durante un colpo singolo, oppure se la modalità di fuoco viene cambiata con un comando `M8` durante un colpo.
* Impulsi di vibrazione MAMEHOOKER con durate personalizzate (`R1x0`/`R1x1`): la pistola ora esegue tutti gli impulsi richiesti. Prima si fermava dopo il primo e ignorava i comandi di impulso successivi.
* MAMEHOOKER: se spegni l'interruttore fisico del solenoide o della vibrazione durante il gioco, gli effetti in corso (acceso o impulsi) vengono annullati e non ripartono più da soli quando lo riaccendi. Il comando successivo del gioco funziona normalmente.
* Modalità pausa: se attivi o disattivi rumble o solenoide dopo aver salvato, puoi salvare di nuovo nella stessa pausa. Prima il secondo salvataggio non faceva nulla.
* App desktop, **Mappatura Pulsanti**: quando cambi il tipo di un'uscita (mouse, tastiera, gamepad), la pistola riceve l'uscita mostrata. Prima poteva riceverne un'altra.

### Passaggio dalla 6.2.1

* È consigliata un'installazione pulita; annota prima le impostazioni, poi configura e calibra di nuovo. La cancellazione elimina tutte le impostazioni e i profili salvati.
* Usa la nuova WebApp o l'App desktop ESP32 compatibile; le App di configurazione precedenti non funzionano con il nuovo protocollo. Uscite di gioco e comandi MAMEHOOKER restano invariati.
* Usa firmware della stessa release per lightgun, dongle e pedale. Mentre la pistola esegue la WebApp offline (B premuto all'avvio), la sua porta seriale USB non è disponibile.
* I file di layout esportati con la 6.2.1 non si possono importare: annota i pin prima dell'aggiornamento, reimpostali ed esporta un nuovo file.
* Se il pin del sensore di temperatura è assegnato ma il TMP36 non è montato, il solenoide non scatta (la WebApp mostra **Temperatura: ERRORE**). I layout predefiniti di ESP32-S3 DevKitC-1 e Waveshare ESP32-S3 Pico assegnano questo pin: senza il sensore, attiva **Usa pin personalizzati** in **Layout Scheda** e imposta **Sensore di temperatura** su **Non assegnato**.

---

## [6.2.1] - 2026-06-30

### Aggiunte
* **Assegnazione fissa della porta COM (USB Serial Number):** Aggiunto un numero di serie USB univoco al descrittore USB della scheda ESP32 della lightgun. Questo garantisce che Windows assegni sempre la stessa porta COM alla stessa lightgun, indipendentemente dalla porta USB o dal dongle USB utilizzato.
