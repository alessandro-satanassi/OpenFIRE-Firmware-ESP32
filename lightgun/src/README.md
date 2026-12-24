<a id="english-version"></a>

[Back to Home](../../README.md#english-version) / [Lightgun Firmware](../README.md#english-version) / **Operational Manual**

<p align="center">
  <a href="#english-version"><img src="../../docs/img/gb.png" width="20" alt="English"> English Version</a> &nbsp;•&nbsp; <a href="#versione-italiana"><img src="../../docs/img/it.png" width="20" alt="Italiano"> Versione Italiana</a>
</p>

# OpenFIRE - The Enclosed Instruction Book!

*... adapted for ESP32 from the original [OpenFIRE](https://github.com/TeamOpenFIRE/OpenFIRE-Firmware/blob/OpenFIRE-dev/OpenFIREmain/README.md) project repository.*

This manual takes you from a freshly flashed gun to your first game: placing the IR emitters, configuring the gun, calibrating it, and everything you can do from the gun itself while playing.

## Table of Contents:
 - [IR Emitter Setup](#ir-emitter-setup)
 - [Board Configuration](#board-configuration)
   - [Configuration with the WebApp](#configuration-with-the-webapp)
   - [Normally closed (NC) inputs](#normally-closed-nc-inputs)
   - [Saving the pin layout to a file](#saving-the-pin-layout-to-a-file)
   - [Special boot modes](#special-boot-modes)
   - [Camera, display and startup settings](#camera-display-and-startup-settings)
   - [Video scope](#video-scope)
 - [First-time Setup](#first-time-setup)
 - [Operations Manual](#operations-manual)
   - [Your First Game](#your-first-game)
   - [Run Modes](#run-modes)
   - [Default Buttons](#default-buttons)
   - [Default Buttons in Pause Mode](#default-buttons-in-pause-mode-hotkey)
   - [Controls for Simple Pause Menu](#controls-for-simple-pause-menu)
   - [How to Calibrate](#how-to-calibrate)
   - [IR Camera Sensitivity](#ir-camera-sensitivity)
   - [Profiles](#profiles)
   - [Software Toggles](#software-toggles)
   - [Saving Settings to Flash](#saving-settings-to-flash)
   - [Test Mode](#test-mode)
 - [Common Problems](#common-problems)
 - [Known Limitations](#known-limitations)
 - [Force Feedback Programs and Multiplayer](#technical-details--assorted-errata)
   - [Serial Handoff (Mame Hooker) Mode](#serial-handoff-mame-hooker-mode)
   - [Multiple Guns and Multiplayer](#multiple-guns-and-multiplayer)

## IR Emitter Setup

The gun tracks its aim using four infrared emitters placed around the screen. They can be arranged in two ways:

 - **Square / rectangular layout (recommended):** two LEDs at the top and two at the bottom of the display, aligned in two columns. A vertical rectangle leaves more room for movement with a narrow camera field of view. A wider rectangle, including the screen corners, can improve precision when all four emitters remain in view. The alignment assistant suggests a spacing for your setup. Avoid a square or an almost square rectangle.
 - **Diamond layout:** one LED at the centre of each side of the display (top, bottom, left and right), not at the corners.

**Moving Square emitters to the screen corners:** keep **Square** selected in the calibration profile, calibrate again and save. There is no separate vertical or wide setting to choose: the gun works it out from the calibration.

Use **940 nm IR emitters for DFRobot/Wii** and **850 nm for PAJ7025R2/R3**. The wavelength must match the camera: raising the sensitivity cannot make up for the wrong LEDs or a poor placement.

With a DFRobot/Wii camera and a small PC monitor, two Wii sensor bars are enough, one above the screen and one below. On a TV, build or buy a set of high-power IR LEDs and arrange them like larger sensor bars at the top and bottom of the display.

The **OpenFIRE ESP32 WebApp** has an alignment assistant that shows where to place the emitters on your display: open it with the **Emitter Alignment** button in the menu bar, or from ***Help → Open IR Emitter Alignment Assistant***.

In the fullscreen assistant, choose the screen format and size, camera and add-on lens. On opening, the playing distance starts at the minimum with a good movement margin; changing the setup or switching between Square and Diamond keeps your chosen distance. Adjust it in 10 cm steps, up to 10 m, or press **Set ideal minimum distance** below the slider to find it again for the current setup. If a good margin is not possible within that range, the button selects 10 m with the appropriate warning.

**Square** positions and centimetre measurements update with your playing distance, prioritising aiming precision, then LED visibility. As the distance increases, the LEDs stay in place or move farther apart; wider spacing is suggested when the estimate supports it. If you are too close for any placement, the assistant shows the first usable placement farther back, with the colour describing its limits at your selected distance. **Diamond** stays at the centre of each edge. Hide the controls to see the placement markers clearly. The assistant also works without a connected gun and does not change its settings.

**Force legacy placement**, below the distance group, locks and dims the settings: Square uses the fixed 0.711 base/height ratio, while Diamond stays at the edge centres. Select Square or Diamond before enabling it. Press the button again to restore your choices and automatic placement. These LED positions work well in most situations, but they are not optimised for your setup. Legacy mode does not assess camera coverage or suggest a playing distance.

**Green** checks four LEDs with the gun upright and at least three when rolled up to 15° to either side, with room for side movements and a small step forward. **Orange** means less room to move; **red** warns that some LEDs may leave the view even with the gun upright. Add-on lenses use the entered factor combined with the camera’s native field of view. These are geometric estimates, not a guarantee of detection range. Check the four screen corners in the IR camera test. You can calibrate farther back and then play at your chosen distance without moving the LEDs; after moving them, calibrate again.

<table>
  <tr>
    <td valign="middle" width="33%">
      <a href="../docs/img/IR_Emitter_app_001.png">
        <img src="../docs/img/IR_Emitter_app_001.png">
      </a>
    </td>
    <td valign="middle" width="33%">
      <a href="../docs/img/IR_Emitter_app_002.png">
        <img src="../docs/img/IR_Emitter_app_002.png">
      </a>
    </td>
    <td valign="middle" width="33%">
      <a href="../docs/img/IR_Emitter_monitor.jpeg">
        <img src="../docs/img/IR_Emitter_monitor.jpeg">
      </a>
    </td>
  </tr>
</table>

## Board Configuration

Everything is configured with the **OpenFIRE ESP32 WebApp**: pins and buttons, camera, calibration profiles, force feedback, plus input, feedback and IR camera tests. There are two ways to open it:

- **online**, from a computer browser with Web Serial support, such as Chrome or Edge;
- **[offline](#configuration-with-the-webapp)**, from the WebApp stored in the gun itself. It works with any current browser, including Firefox, Safari and phone browsers, and needs no Internet connection.

If you prefer a program to install, or your browser is too old for either WebApp, a compatible desktop App, based on the App of the original OpenFIRE project, can be downloaded from the [Tools page](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-Tools/?lang=en) (also linked from the [project hub](https://alessandro-satanassi.github.io/OpenFIRE-ESP32/?lang=en)). Use the **OpenFIRE App CUSTOM for ESP32 7.x firmware** section: the other Apps on that page, including those of the original project, do not work with this firmware.

While a configuration page is connected, the gun is in configuration mode and does not act as a mouse or controller. Save your changes and wait for the confirmation before disconnecting or switching off. If a save is not confirmed, follow the message shown, reconnect and check the settings: do not assume the save went through.

<a id="configuration-with-the-webapp"></a>

### Configuration with the WebApp

**Online, from a computer:**

1. Switch on the lightgun normally, without holding any buttons. Connect its USB OTG port with a data cable, or plug in its paired wireless dongle.
2. Open the [WebApp](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebApp/?lang=en) in Chrome or Edge.
3. Click **Connect a Lightgun** and choose the serial port of the lightgun (or of its dongle). The page recognises the firmware version and opens the WebApp made for it.
4. Configure, calibrate and test the gun, then save. Close other configuration pages and serial programs that could be using the same port.

**Offline, with the WebApp stored in the lightgun:**

Switch on the gun holding **B** for about 2 seconds (see [Special boot modes](#special-boot-modes)). No Internet connection and nothing to download.

- **Wi-Fi, phones included:** join the **OpenFIRE_Config** network. If a welcome page appears, choose to stay connected even without Internet (on some Android phones, the menu option to use the network as it is). Then open your **normal browser**, not the welcome window, and go to **http://openfire.local/**, or to **http://192.168.4.1/** if that address does not work.
- **USB cable:** on a computer that supports USB networking (NCM), connect the gun directly and open **http://192.168.7.1/** (**http://openfire.local/** may also work). Wi-Fi is not needed.
- **Battery-powered gun:** keep the dongle plugged in and paired: without a USB cable, the gun completes its startup, and turns on the **OpenFIRE_Config** network, only after connecting to the dongle. No USB cable is needed to configure it over Wi-Fi. Connecting the WebApp puts the gun in configuration mode: normal play is suspended until you disconnect.
- **Disconnect:** **Disconnect**, in the status bar, gives the gun back to normal play without closing the page, and the page stops connecting by itself; **Connect** connects it again, with no port to choose.
- **Serial port:** in this mode the gun's USB serial port is replaced by the network connection. Online configuration and serial programs such as MAMEHOOKER are not available on the gun's USB port until you restart the gun normally. The dongle keeps its serial port, but do not use it with another program while the WebApp is connected to the gun.

Use one configuration page at a time. When you have finished, save, close the page and **restart the gun without holding any buttons** to return to normal play.

<a id="normally-closed-nc-inputs"></a>

### Normally closed (NC) inputs

Buttons, pedals and switches are normally open: they connect their pin to GND when pressed or on. A **normally closed** device, such as the loader switch of the Blamcon Vyper, does the opposite. To use one, in **Board Layout** of the WebApp or the desktop App:

1. Tick **Use Custom Pins**.
2. Turn on **View > Show Unsafe Settings**, then tick **Edit NC Inputs** to show the **NC** boxes next to the pins. When this option is disabled, inverted pins only show the label **NC**. The option is not saved: it is disabled whenever you connect or turn off **Show Unsafe Settings**, to prevent accidental changes. Existing inversions are kept.
3. Tick **NC** next to the input, then **Save and Send Settings**.

The **NC** box appears only for buttons, pedals wired to the gun (not the wireless pedal) and the Rumble, Solenoid and Autofire switches. The inversion belongs to the function, so it follows it if you move it to another pin. If you take the function off its pin, its NC box is cleared. With the board's default layout (Use Custom Pins off) no input is inverted. The inversion also applies to the startup shortcuts (Trigger + A, B).

After saving, check the result in the **Gun Tests** tab: a button lights up only while it is pressed and a switch is green only while it is on, whatever its contact type.

<a id="saving-the-pin-layout-to-a-file"></a>

### Saving the pin layout to a file

With **Use Custom Pins** ticked, **User Layouts → Export Custom Layout...** in **Board Layout** saves your pin assignment, NC boxes included, to a file. **Import Custom Layout...** loads it back, for example after a clean installation or on another gun with the same board. Importing replaces the pin assignment and the NC boxes with those in the file; then check the pins and click **Save and Send Settings**. The WebApp and the desktop App use the same files.

A file that cannot be used is refused and nothing is changed: **Board Doesn't Match** usually means it was made for another board, **File Read Error** that it is damaged or incomplete.

Layout files exported from the original OpenFIRE firmware use a different format and cannot be imported (**File Read Error**): set the pins again in **Board Layout**, then export a new file.

<a id="special-boot-modes"></a>

### Special boot modes

Hold the buttons **before switching on or resetting** the gun and keep them pressed for about **2 seconds**, until the mode starts. These shortcuts need a gun already running this firmware, with its buttons mapped and working.

| Buttons held at startup | Result |
| --- | --- |
| None | Normal operation. |
| **Trigger + A** | Firmware update mode; the OLED, if fitted, shows **Ready for firmware update**. Connect the gun's own USB OTG port and use the [Web Flasher](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebFlasher/?lang=en). |
| **B** | Offline WebApp over Wi-Fi and, with a USB cable, over USB networking. On the OLED the top bar is inverted and shows a gear icon. |

If both combinations are held, the firmware update takes priority. **A and B are the gun's own buttons, not the BOOT button on the board.** On a blank board, with older firmware or when the shortcuts cannot work, use the board's BOOT/RESET buttons instead.

You do not always need the shortcut: on a gun running normally, the Web Flasher can switch it to update mode by itself, and so can **Restart Microcontroller in Firmware Update Mode** in the WebApp's *Gun Tests* tab. After this restart the serial port changes: start the installation again and choose the new port. The firmware cannot be installed through the wireless dongle or over Wi-Fi.

When installing, choose the file for your **board and its flash/PSRAM variant**; the camera does not matter. **Base Update** keeps your settings, **Clean Install** erases all settings and calibrations and writes the same firmware. When the board ran other firmware before, a clean installation is recommended: note your settings first, then configure and calibrate again.

### Camera, display and startup settings

- **Camera:** in **Gun Settings → CAMERA Model**, choose **DFRobot SEN0158 / WiiCam**, **PixArt PAJ7025 R2** or **PixArt PAJ7025 R3** to match your camera (enable **Unlock CAMERA Modification** if the choice is locked). Then assign its pins in **Board Layout**: **Camera SDA** and **Camera SCL** for the DFRobot/Wii, or **Camera SPI MISO**, **MOSI**, **SCK** and **CS** for the PixArt cameras, besides power and ground. Save, and calibrate again after changing camera, lens or emitter placement. The R3's wider lens helps when playing close to the screen; it does not by itself give more accuracy or range. After a clean installation the camera is set to **DFRobot SEN0158 / WiiCam**: with a PAJ7025R2 or R3, select it and set its pins before calibrating, otherwise the WebApp reports **Device Error: Camera not available!**
- **Parallax correction (camera below the sight):** in the same **CAMERA Model** box, also behind **Unlock CAMERA Modification**. It corrects the aim when the camera sits lower than the sight and you play closer to or farther from the screen than where you calibrated: without it the aim drifts up as you step back and down as you get closer. Leave it at **0** when the camera is on the sight line. **Starting value**, for each cm between camera and sight: about **3** on a 27" monitor, about **1.5** on a 55" TV (exact value: cm between camera and sight × 100 / cm between the top and bottom LEDs). **Fine tuning**: calibrate, step back to about one and a half times that distance and aim at a point; cursor above the point: raise the value by 1, cursor below: lower it by 1. Calibrate each profile once after setting it.
- **Camera lens refinement (optional):** in the same **CAMERA Model** box, behind **Unlock CAMERA Modification**. It measures the lens of your own camera; useful above all with the wide-angle PAJ7025 R3. Do it **before** calibrating, with the camera model already saved. Press **Refine lens...**: a fullscreen window guides you in three steps, with one instruction at a time on screen: (1) move the gun slowly over the whole screen until every square is green; (2) bring the white crosshair into the yellow circle, coming closer or stepping back when asked; (3) rotate the gun on its own axis, like turning a key, to one side and, holding it there, move the crosshair slowly until that side turns green, then do the same on the other side. Steps already covered are skipped; when everything is green the computation starts by itself (**Esc** cancels at any time). The result shows the current values next to the calculated ones: **Apply** when better values were found; **Keep current** (suggested) when the calculated values do not clearly improve on the current ones; **Close** when nothing needs to change or no reliable change was found; **ERROR** in place of the calculated values when the computation fails (**Retry**). After applying, **save** and **calibrate again every profile you use**. The values belong to the camera, not to a profile: choosing another camera model brings back its default values, and so does **Default values**. Details: [lens correction, section 12](../lib/OpenFIREPosition/OpenFIRE-Lens-Correction-EN-IT.md#english).
- **OLED display:** disabled by default. Enable **Enable OLED Display (SSD1306 128x64)** in **Gun Settings → I2C Peripherals**, assign **Peripherals SDA** and **Peripherals SCL** in **Board Layout** to the pins the display is wired to, then save and restart. If the display stays blank, try **Use Alternative Device Address**.
- **Startup mode:** choose **Absolute Mouse** (default), **Gamepad (right stick)** or **Gamepad (left stick)** in **Gun Settings → Input / Output**, then save. This is the output used at the next normal startup; you can still change it from pause mode, until the gun is switched off, and a force feedback program or a script can change it with the serial commands `M0x0` (absolute mouse), `M0x1` (gamepad, right stick) and `M0x1L` (gamepad, left stick).
- **Wireless pedal** (**Gun Settings → Input / Output**): enable it only if you use the wireless pedal, and leave both wired pedal inputs unmapped; otherwise disable it, so the gun does not search for a pedal at every start. A mapped wired pedal always takes priority. The wireless pedal works when the gun plays through the dongle; with the gun connected to the computer by USB cable, use a wired pedal.
- **Wireless power saving** (**Gun Settings → Input / Output → Wireless power saving, standby after:**): when the gun runs on battery and plays through the dongle, it saves battery by going into standby.

  - **Setting:** the gun goes into standby after the selected period of inactivity, for example when you put it down. Choose **5**, **15** (default), **30** or **60 minutes**, or **Disabled** to keep it always awake. The change takes effect once saved, without restarting. The gun never goes into standby with the USB cable, while it is connected to the WebApp, in pause mode or during calibration.

  - **In standby:** the radio and the OLED display switch off, rumble and solenoid stay off, and the board's built-in RGB LED (or, if fitted, the first LED of the external NeoPixel strip) blinks faintly amber every 3 seconds.

  - **Waking up:** **pull the trigger**. The gun reconnects to the same dongle in a moment, and this pull is not sent to the game as a shot. Other buttons and the wireless pedal do not wake it. If the dongle no longer answers (computer switched off, dongle unplugged or restarted), the gun restarts as at power-on and searches for it again.

- **Wireless transmit power** (**Gun Settings → Input / Output → Wireless transmit power:**, shown only with **View > Show Unsafe Settings**): the power with which the gun transmits to the dongle and the pedal in wireless mode. Choose one of the levels the ESP32-S3 radio really uses: 2, 5, 7, 8.5, 11, 13, 14, 15, **16.5** (default), 18 or 20 dBm. Lower uses less battery but reduces the range; higher increases the range. Save, then restart the gun: it takes effect at the next start. On battery it is also the power of the **OpenFIRE_Config** network, which uses the same radio.

<a id="video-scope"></a>

### Video scope

The **OpenFIRE Scope** is an optional round display mounted on the gun as a sight: it shows the game magnified around where you aim. The video comes from the PC through a **Scope Dongle** and the **OpenFIRE Scope Daemon**; the gun only gives the scope its player number and how much you tilt the gun, so the image stays upright. Building the scope and its dongle is explained in the [scope guide](../../scope/README.md#english-version).

1. **Wiring:** connect the scope to the gun with 4 wires: **5V** to 5V, **GND** to GND, the scope's **GPIO 10** (TX) to a free pin of the gun, and the scope's **GPIO 9** (RX) to another free pin. TX goes to RX and RX goes to TX.
2. **Pins:** in **Board Layout**, assign **Scope UART RX** to the pin wired to the scope's GPIO 10, and **Scope UART TX** to the pin wired to the scope's GPIO 9. Save and restart the gun.
3. **Use:** the scope works with the gun both on the USB cable and through the dongle. It shows the same player number as the gun (`P1`–`P4`, see [Multiple Guns and Multiplayer](#multiple-guns-and-multiplayer)), and goes to sleep and wakes up with the gun's standby.
4. **Video:** plug a Scope Dongle into the computer, then download the OpenFIRE Scope Daemon and run it: **[https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest)**. What to do the first time and every time you play, step by step: [Quick Start of the scope](../../scope/README.md#quick-start).

## First-time Setup
After a new installation, or a clean installation, the gun has no calibration yet: it waits for the first one and does not move the pointer; the board's RGB LED, if present, blinks orange.

1. Connect the gun to the WebApp. If your wiring differs from the default pinout, map at least the *Trigger* and *Button A* in *Board Layout*; select your camera, check the buttons in the *Gun Tests* tab, then save.
2. Start the calibration with one of the *Calibrate Profile* buttons in the *Calibration Profiles* tab. If you prefer to calibrate from the gun, disconnect the App, restart normally and pull the trigger to start the procedure (see [How to Calibrate](#how-to-calibrate)).
3. After accepting the calibration in the App, save and wait for confirmation. The first calibration performed from the gun, when no calibration is stored, is saved automatically after you confirm it.

If the camera is not available (for example because the wrong model is selected), pulling the trigger does not start the calibration: fix the camera settings in the WebApp first.

## Operations Manual
The gun works as an absolute-positioning mouse: wherever you aim, the pointer goes. You can choose a gamepad output instead with the **Startup mode** setting, and a force feedback program such as MAMEHOOKER can switch it during a game (see [Serial Handoff](#serial-handoff-mame-hooker-mode)). You can also switch it from pause mode, until the gun is switched off.

**How the computer sees the gun:** the gun, or its dongle, appears as standard USB devices (an absolute-positioning mouse, a keyboard and a gamepad), so no drivers are needed and games and emulators use it like any mouse or controller. The position is updated 209 times per second, about every 4.8 ms, over USB and wirelessly alike. You can check it on your computer with **Measure Polling Rate**, in the menu bar of the WebApp and of its home page on the web (not on the page stored in the gun, where the browser does not see every report) or next to the COM port in the desktop App: with the gun not connected to the App and in mouse output, keep moving it inside the test; the average should be about 209 Hz. To make the solenoid, rumble, LEDs and OLED counters follow what happens in the game, you also need a force feedback program such as MAMEHOOKER; without it, force feedback reacts to the trigger only.

Buttons in pause mode, and the combination that enters it, act when you release the last button of the combination: this is how the gun tells a combination from a single press.

While the gun is paused, and during the calibration started from the gun, any serial terminal (the Arduino IDE Serial Monitor, *PuTTY*, *screen*...) shows extra information, such as the current camera sensitivity.

### Your First Game

For a first test, use one gun with the default **Absolute Mouse** output:

1. Save the settings, disconnect and close the configuration App. If you started the offline WebApp by holding B, restart the gun without holding any buttons.
2. Aim at the desktop to check that the pointer follows your aim, then open your game or emulator.
3. In the game's input settings, enable mouse/lightgun input and select the gun as Player 1's aiming device, if the game offers a device selector. Map the trigger to fire and A/B to reload or the actions the game needs. By default they send the left, right and middle mouse buttons respectively; see [Default Buttons](#default-buttons).
4. Test aiming and the buttons in the game. Some games have their own calibration or require a particular input mode: follow their instructions. If aiming works on the desktop but not in the game, check the game's input settings before repeating the gun's calibration.

**Try your gun with OpenFIRE ShootingGallery**

After configuring and calibrating your gun, save the settings and close the WebApp. Try **OpenFIRE ShootingGallery**, an arcade mini-game created specifically to test aiming and shooting. Use **Absolute Mouse** mode: with the default button mappings, the trigger fires and A reloads.

[Play online or download for Windows, Linux and macOS](https://alessandro-satanassi.itch.io/openfire-shootinggallery) · [Watch the demo](https://youtu.be/WzNxs4hhthE)

You do not need MAMEHOOKER just to aim and shoot. Set up [game-driven force feedback](#serial-handoff-mame-hooker-mode) afterwards, if you want the recoil, lights and counters to follow the game. For more than one gun, see [Multiple Guns and Multiplayer](#multiple-guns-and-multiplayer).

### Run Modes
Each profile has one of these modes:
1. **Normal** - the position follows every frame of the camera, with no averaging.
2. **Averaging** (**1-Frame Avg** in the WebApp) - the position is the average of the current and the previous frame.
3. **Averaging2** (**2-Frame Avg** in the WebApp) - the position is a weighted average of the current frame and the two previous ones.

The averaging modes slightly reduce jitter without adding noticeable lag. The ESP32 port already filters jitter on its own, so **Normal** is the recommended mode.

### Default Buttons
- Trigger: Left mouse button
- A: Right mouse button (in Low Buttons Mode, Start if pressed off-screen)
- B: Middle mouse button (in Low Buttons Mode, Select if pressed off-screen)
- C/Reload: Mouse button 4 / Side Button 1 / Back
- Pump Action (Cabela's and similar): Right mouse button
- Start: 1 key
- Select: 5 key
- Up/Down/Left/Right: Keyboard arrow keys
- Pedal: Mouse button 4 / Side Button 1 / Back
- Alt Pedal: Mouse button 5 / Side Button 2 / Forward
- C + Start: Esc key
- Home: enter pause mode

**Low Buttons Mode** (**Gun Settings → Input / Output**) is meant for guns with few buttons: when enabled, A and B pressed while aiming off-screen act as Start and Select. Every button can be remapped in the **Button Mapping** tab.

**Analog stick:** with **Analog Stick X** and **Analog Stick Y** assigned in **Board Layout**, the **Analog Stick** box of the **Button Mapping** tab chooses whether the stick works as a gamepad stick, the D-pad or the keyboard arrows. If a direction comes out reversed, for example pushing up moves down, enable **Invert X Axis** (left/right) or **Invert Y Axis** (up/down) and save; the **Gun Tests** tab shows the result straight away.

**Entering pause mode:** press C + Select (default), the *Home* button if you have one, or, if hold-to-pause is enabled, hold the trigger and A **while aiming away from the screen** (pointing at the floor works well).

**Which pause mode is active?** By default the gun uses the **Hotkey** pause mode: once paused, each button or combination listed below does its job directly. To use the **Simple Pause Menu** instead (a list of options scrolled with the buttons, easiest with an OLED display), enable **Simple Pause Menu** in **Gun Settings → UI and UX**. Pausing with Trigger + A needs **Hold to Pause Enabled** in the same group, where you also set the hold time. Save after changing these options.

#### Default Buttons in Pause mode (Hotkey)
- A, B, Start, Select: select a profile
- Start + A: Normal mode (no averaging)
- Start + B: averaging on, switching between the two averaging modes (a serial terminal shows which)
- B + Down: lower the IR camera sensitivity (a serial terminal shows the level)
- B + Up: raise the IR camera sensitivity (a serial terminal shows the level)
- C/Reload: exit pause mode
- Left: rumble on/off *(only without a rumble hardware switch)*
- Right: solenoid on/off *(only without a solenoid hardware switch)*
- Trigger: start calibration
- Start + Select: save settings to the gun's memory
- Select + Up / Select + Down: next / previous output mode (Absolute Mouse, Gamepad right stick, Gamepad left stick). The top line of the OLED display and the LED show the new mode (green: mouse, blue: right stick, cyan: left stick); it lasts until the gun is switched off and is not saved.

#### Controls for Simple Pause Menu
- A or Up: move up
- B or Down: move down
- Trigger: select the option
- C: exit pause mode
  - Holding A or B for half the hold-to-pause time (just over a second with the default 2.5 seconds) also exits the menu.

Options, from first to last before the list starts again:
* **Calibrate** - calibrate the current profile (always the first option)
* **Profile Select** (submenu)
  * Choose profile 1-4 with the navigation buttons and the trigger, or press C to go back.
* **Output Mode** (submenu)
  * Choose Absolute Mouse, Gamepad Right Stick or Gamepad Left Stick with the navigation buttons and the trigger, or press C to go back. The mode in use is marked with an asterisk. It lasts until the gun is switched off and Save Gun Settings does not store it: the startup mode is set in the WebApp.
* **Save Gun Settings** - save settings to the gun's memory
* **Rumble Toggle** - rumble on/off *(when rumble is enabled and no switch is fitted)*
* **Solenoid Toggle** - solenoid on/off *(when the solenoid is enabled and no switch is fitted)*
* **Send Escape Keypress** - send the Esc key to the PC

### How to Calibrate

Calibration teaches the gun where the edges of your screen are, so the pointer lands exactly where you aim. Each profile has its own calibration; do it again after moving the emitters or changing the camera or lens.

**Before you start:** stand in front of the centre of the screen at your usual playing distance (but not closer than the distance below), hold the gun upright without rotating it around the barrel, and aim carefully at each target.

**Distance:** while you calibrate, the camera must see all four emitters even when you aim at the edges and corners of the screen: closer than this the shots at the edges are refused. The table gives the minimum distance from the screen, with about 10% margin, in the worst case (emitters at the corners of the screen, or at the centres of its edges with Diamond). If you play closer, calibrate from this distance and then move closer: the gun adapts to the distance, only near the edges it works with fewer emitters in view. If you cannot calibrate from this distance, use the [tolerant calibration](#tolerant-calibration) of the WebApp.

| 16:9 screen | DFRobot / Wii | PixArt PAJ7025 R2 | PixArt PAJ7025 R3 |
| --- | --- | --- | --- |
| 24" | 2.0 m | 1.8 m | 0.6 m |
| 32" | 2.7 m | 2.3 m | 0.8 m |
| 43" | 3.6 m | 3.2 m | 1.1 m |
| 55" | 4.6 m | 4.0 m | 1.4 m |
| 65" | 5.5 m | 4.8 m | 1.6 m |
| 75" | 6.3 m | 5.5 m | 1.8 m |

For any other screen: its width × 3.8 (DFRobot / Wii), × 3.3 (PAJ7025 R2), × 1.1 (PAJ7025 R3, from the nominal data of its lens).

You can calibrate from the WebApp (or the desktop App), which guides you and checks the IR emitters at every shot, or directly from the gun.

**From the WebApp or the desktop App**

Open the *Calibration Profiles* tab and click the *Calibrate Profile* button of the profile you want. A full-screen window shows ten targets in turn: centre, top edge, bottom edge, left edge, right edge, the four corners (top right, bottom right, bottom left, top left) and centre again. Shoot each target with the trigger. The corners also measure how the emitters sit around the screen and correct small differences in their placement.

- **Crosshair colour:** green when the camera sees all four emitters well, the best moment to shoot; orange when an emitter is weak (the shot is accepted, but a brighter emitter gives a steadier aim); red when an emitter is not seen.
- **Refused shots:** while the crosshair is red the shot is refused and the window explains why. Bring the missing emitter back into view (step back if it leaves the view at the screen edges), or check the emitter, your distance and the [camera sensitivity](#ir-camera-sensitivity), then shoot again. It can happen with a green crosshair too, when an emitter disappears for an instant: hold your aim steady and shoot again.
- **Lightgun rotated too much:** a shot is also refused while the gun is rotated around the barrel beyond about 15 degrees with a 16:9 screen (18 with 4:3), well before it could mix up the emitters, and the WebApp window says so. Hold the gun upright and shoot again.
- **IR LEDs panel**, bottom right: the four emitters in their layout (Square or Diamond), each in the same colour scale as the crosshair; the crosshair takes the colour of the weakest one. An emitter that is not seen is a red dashed circle with a red X.
- **Progress:** ten dots above the title show which target you are on. A brief white flash on the crosshair confirms an accepted shot; the target then glides quickly to the next point. The calibration is not saved yet at this point.
- **Legend**, bottom left: explains signal strength, the size of the IR points and the not-detected symbol.

After the last target the window switches to aim verification: aim around the screen, especially at the edges and corners, and check that the pointer stays on your line of sight. Pull the trigger to accept, press A or B to repeat the calibration, or press C to leave without changes (in the WebApp, ESC on the keyboard works too). Then **save**.

<p align="center">
  <img src="../docs/img/webapp_calibration_ir.png" alt="Calibration in the WebApp: red crosshair, panel with the four emitters, one of them not seen, and the message that the shot was refused because the camera does not see all four IR emitters" width="70%">
</p>

<a id="tolerant-calibration"></a>
**Tolerant calibration**

If you cannot step back far enough and the shots at the edges keep being refused, tick **Tolerant calibration** below the *Calibrate Profile* buttons before you start. It is off every time the WebApp opens, so the standard calibration stays the default.

- **What it accepts:** the two shots at the centre still need all four emitters. At the four edges two emitters in view are enough (usually the two on the side you are aiming at), and at the corners even fewer. The emitters out of view are rebuilt from the last complete shape seen.
- **Crosshair colour:** at the edges, with fewer than two emitters seen the crosshair turns red; otherwise its colour shows the signal strength, as in the standard calibration (a very weak emitter can turn it red too). At a corner with fewer than two emitters it turns grey instead: you can still shoot and go on, but that corner is not used in the calculation.
- **Checks that stay active:** at the edges, with at least two emitters in view, a shot is refused while the gun is rotated too much around the barrel, while the aim is still far from the target (*aim at the target before shooting*), or while the position has not been updated yet (*keep aiming at the target, then shoot again*; `HOLD AIM STEADY` on the OLED display). If one of these refusals persists while you are aiming at the target, aim towards the centre of the screen for a moment, until the camera sees at least three emitters, then go back to the target (*if it persists, aim towards the centre for a moment, then back at the target*). A shot at a corner is never refused: with fewer than two emitters, or when one of these checks fails, it is accepted, but that corner is not used in the calculation. These checks do not recognise a small offset from the target: aim carefully at each one.
- **Precision:** when the camera sees at least two emitters at the corners too, the result is usually very close to the standard calibration. With fewer corners measured the calibration has less information and can be less precise. When there is not enough data, the verification screen shows *Calibration not completed*: press A or B and repeat it, holding your aim steady before each shot and, if needed, stepping back a little.

Use it only when the standard calibration cannot be completed from your playing position: when it can, the standard one stays the most precise.

**From the gun**

At the first startup after a new or clean installation, pull the trigger once to start the procedure. This first press is not a calibration shot: it is followed by **ten target shots** (centre, top, bottom, left, right, the four corners from top right clockwise, centre), then a trigger press to confirm the aim check. For later calibrations, enter pause mode and select the profile as described below. The calibration from the gun is always the standard one.

1. Select the profile to calibrate, with A/B/Start/Select in Hotkey pause mode or from the Simple Pause Menu, and pull the trigger.
2. Aim at the centre of the screen and pull the trigger while keeping a steady aim.
3. The cursor moves to the four edges in turn: top, bottom, left and right. At each edge it traces a small circle touching the edge: shoot **the point where the circle touches the screen edge**, not the centre of the circle.
4. The cursor then moves to the four corners in turn: top right, bottom right, bottom left and top left. At each corner the small circle touches both edges: shoot **the exact corner of the screen**, where the two edges meet, not the centre of the circle.
5. When the cursor returns to the centre, aim at the centre of its small circle and shoot.
6. The new calibration is applied so you can check it: aim at the edges and corners and see that the pointer stays on your line of sight.
   - Pull the trigger to accept the calibration.
   - Press A or B to start again from step 2.
   - Press C/Reload at any time, or A/B before the final check, to cancel and keep the previous calibration. During the very first calibration after a clean installation the buttons cannot cancel it; in the WebApp, ESC still closes the calibration window.

With an OLED display, the screen below the status bar guides you: a small TV with a crosshair shows where the current target is on your monitor, together with the step (**1/10** to **10/10**), the target (`CORNER` for the four corners) and `SHOOT`. At the end it shows `CHECK AIM`, `TRIGGER: CONFIRM` and `A/B: REPEAT`. The white dots on the display are the emitter positions the gun is tracking; some may be estimated, so four dots do not guarantee that the camera really sees all four emitters. The detailed checks on the emitters (crosshair colour, IR LEDs panel) are only available in the WebApp and desktop App windows, but from the gun too a target shot is refused while the camera does not see all four emitters or while the gun is rotated too much around the barrel: for a few seconds the top line of the display shows `LED NOT SEEN` or `HOLD GUN UPRIGHT` instead of the profile. Bring the emitter back into view (step back if it leaves the view at the screen edges) or hold the gun upright, then shoot again.

The first calibration performed from the gun, when no calibration is stored, is **saved automatically** when you confirm it. A calibration started from pause mode stays active only until you switch the gun off: **save it**, with Start + Select in Hotkey pause mode, with Save Settings in the Simple Pause Menu, or from the WebApp. Otherwise the previous saved calibration is restored at the next startup.

### IR Camera Sensitivity
The camera sensitivity can be adjusted per profile. Keep it as high as possible: too low and the pointer loses precision, too high and the camera may pick up reflections that make the pointer jump. The best value depends on your setup: emitter brightness, distance, camera lens and shiny surfaces nearby.

- **Too low:** the pointer moves in coarse steps, as if it had a low resolution. If this happens at maximum sensitivity, the emitters are not bright enough.
- **Too high:** the pointer jumps around erratically. If it happens only when aiming at certain areas of the screen, the camera is seeing a reflection. Lower the sensitivity one step, or better, remove or cover the reflective surface.

The WebApp's IR test (see [Test Mode](#test-mode)) shows every IR point the camera sees, with its size and brightness, which makes reflections easy to find.

### Profiles
The gun has 4 calibration profiles, each with its own calibration, run mode, IR camera sensitivity and IR layout. Select one from pause mode with its button (A/B/Start/Select) or from the profiles submenu of the Simple Pause Menu. The WebApp's **Calibration Profiles** tab shows and changes every profile setting, including **Sensitivity** and **Run Mode**, which pause mode only reports on a serial terminal. Save after changing them.

### Software Toggles
When no hardware switch is fitted, rumble and solenoid can be switched on and off from pause mode (the board's built-in LED shows the colour):
- Left D-Pad: **Rumble** (salmon) - the motor runs briefly when it is switched on.
- Right D-Pad: **Solenoid** (yellow) - the solenoid fires briefly when it is switched on.

The Simple Pause Menu has the same options. The state is kept when you save and restored at the next start.

#### Saving Settings to Flash
Calibrations, profile settings and gun options such as pin mapping and rumble strength are saved in the gun's memory with Start + Select in Hotkey pause mode, with Save Settings in the Simple Pause Menu, or by saving in the WebApp and waiting for the confirmation. The profile selected when you save becomes the one used at the next start; gun settings (pins, force feedback, etc.) apply to *all profiles*. In the WebApp and the desktop App, **Save and Send Settings** pulses while there are unsaved changes.

#### Test Mode
The WebApp's *Gun Tests* tab shows the inputs live while the gun is connected. A box turns red while its button is pressed, and the **Analog Stick** box shows where the stick points. The **Switch** row shows the Rumble, Solenoid and Autofire switches: green when the switch is on, grey when it is off, dashed when no pin is assigned to it. Buttons and switches follow the **NC** setting, so a normally closed contact looks the same as a normally open one. When a TMP36 is fitted, the temperature is shown next to the switches.

The IR camera test shows the IR points as the camera sees them. Open it from the WebApp's *Gun Tests* tab with **Open IR Camera Tester...**. Use it to align the camera while building the gun, to check that all four emitters are tracked and to find reflections. The test uses the settings stored in the gun, so save any change to the IR layout or the sensitivity before opening it; the shape joining the points (a rectangle for Square, a diamond for Diamond) follows the layout of the current profile.

Each emitter circle shows what the camera measures:
- **Size:** follows the size of the light spot. Moving away from the screen makes it only slightly smaller, because it depends mostly on the LED brightness and the camera optics.
- **Fill:** brightest at the centre and fading towards the edge. A full circle is a bright, well detected LED; an almost empty one is a weak LED close to the detection limit.
- **Dashed circle with a red X:** the camera does not see that emitter; its position is only estimated.

The grey crosshair shows where the gun is aiming and the red circle marks the centre of the four emitters. The legend at the bottom left explains every symbol and underlines the layout in use. Green and cyan only tell the emitters apart; they say nothing about signal quality.

<p align="center">
  <img src="../docs/img/webapp_ir_test.png" alt="IR camera test in the WebApp: three emitters seen, with circles of different size and brightness, and one emitter not seen, marked with a red X" width="70%">
</p>

The aim test checks the aim, the buttons and the recoil together, on a fullscreen grid with nine targets (centre, edge midpoints and corners). Open it from the *Gun Tests* tab with **Open Aim Test...**, next to the IR camera tester, in the WebApp or in the desktop App. Like the IR camera test, the aim uses the settings stored in the gun, while the solenoid and the rumble follow the App's toggles, unsaved changes included. The red crosshair follows where the gun aims with the calibration of the current profile: it turns orange when the camera sees only two or three emitters and the aim is estimated, and it dims with *IR emitters not seen* or *Aim unavailable* when the aim cannot be used, for example right after the emitters were out of view. **OFF-SCREEN** appears when the gun points outside the screen. The trigger flashes the crosshair, leaves a hit mark that fades in two seconds (only while the aim is valid) and fires the solenoid, or the rumble, if enabled, when the solenoid is disabled; the other buttons show their name around the crosshair. **H** hides the key line, **F** turns the recoil off and on, and **Esc** closes the test.

## Common Problems

- **After the installation the gun does nothing and the pointer does not move:** a new or clean-installed gun waits for its first calibration (the board's RGB LED, if present, blinks orange). Pull the trigger to calibrate, or calibrate from the WebApp; see [First-time Setup](#first-time-setup).
- **The WebApp does not find the gun's port:** use a USB **data** cable (some cables only charge) and Chrome or Edge on a computer; other browsers can use the [offline WebApp](#configuration-with-the-webapp), and for a browser too old for both see the desktop App in [Board Configuration](#board-configuration). On boards with two USB connectors use the one wired to the ESP32-S3's own USB (OTG): on the DevKitC-1, seen from above with the connectors pointing away from you, it is the one on the right, in front of the built-in NeoPixel LED (the board picture in the WebApp's **Board Layout** tab labels it **USB OTG**). Close other WebApp pages, serial monitors and MAMEHOOKER, which can keep the port busy. If the gun was started holding **B**, its serial port is replaced by the offline WebApp network: restart without holding any buttons.
- **WebApp message "Device Error: Camera not available!":** after a clean installation the camera is set to **DFRobot SEN0158 / WiiCam**. With a PAJ7025R2 or R3, select it in **Gun Settings → CAMERA Model**, set its pins in **Board Layout**, then save and restart. Otherwise check the camera power and that its wires are neither swapped nor assigned to other functions.
- **No IR points in the test, or some are missing:** check that the emitters are on and suit the camera (940 nm for DFRobot/Wii, 850 nm for PAJ7025R2/R3), that the camera can see the whole layout, and that the sensitivity is not too low. Save the sensitivity before opening the test.
- **Calibration does not move on to the next target:** in the WebApp or desktop App (red crosshair) and from the gun (`LED NOT SEEN` on the display) a target shot is refused while the camera does not see all four emitters. In the IR LEDs panel, an emitter marked with a red X must come back into view (step back if it leaves the view at the screen edges); also check that emitter, your distance and the [camera sensitivity](#ir-camera-sensitivity). A target shot is also refused while the gun is rotated too much around the barrel (`HOLD GUN UPRIGHT` on the display): hold it upright. If you cannot step back far enough, use the [tolerant calibration](#tolerant-calibration) of the WebApp. See [How to calibrate](#how-to-calibrate).
- **The pointer does not follow the sight:** calibrate again standing in front of the centre of the screen, without rotating the gun, and check that the profile uses the right IR layout (Square or Diamond).
- **The pointer jumps or shakes:** usually a reflection or another light source (window, lamp, shiny surface) seen as an extra IR point. Find it in the [IR test](#test-mode), remove or cover it, or lower the [camera sensitivity](#ir-camera-sensitivity). Calibrate again after moving the emitters.
- **The gun does not pair with the dongle:** plug in the dongle first and wait about 20 seconds, then switch on the gun without its USB cable connected to the computer (with the cable it plays wired). After unplugging or restarting the dongle, switch off the gun and the wireless pedal, if used. Wait until the dongle is ready to pair, then switch on the pedal first (if used) and the gun afterwards. Use one dongle per gun, with lightgun and dongle firmware from the same release ([dongle guide](../../dongle/README.md#english-version)).
- **The gun stops responding after a while and its LED blinks faintly amber:** it is in wireless power saving standby. Pull the trigger to resume. To change the time or disable it, see **Wireless power saving** in [Camera, display and startup settings](#camera-display-and-startup-settings).
- **The wireless pedal is not found:** it works only with a gun playing through the dongle. Enable **Wireless pedal**, leave both wired pedal inputs unmapped and save; switch on the pedal before the gun. After restarting the pedal, restart the gun as well.
- **The OLED display stays blank:** it is disabled by default; enable it as explained in [Camera, display and startup settings](#camera-display-and-startup-settings).
- **The temperature reading is far too high** (for example about 90 °C at room temperature): give the TMP36 its own ground wire to the board, not shared with the camera ([wiring tip](../README.md#optional-modules)).
- **The wireless connection drops or has a short range:** keep a small clear area around the antenna of the gun's board, with no wires over or right next to it and no metal covering it ([antenna tip](../README.md#mandatory-components-essentials)); the same applies to a home-made dongle or pedal. Also use solenoid power wires of at least 24 AWG, as thinner wires can cause disconnections.
- **A button always reads as pressed, or a switch works the other way round:** it probably has a normally closed (NC) contact. Tick **NC** next to its pin; see [Normally closed (NC) inputs](#normally-closed-nc-inputs). The **Gun Tests** tab shows each input as the gun reads it.
- **Importing a layout file gives "File Read Error" or "Board Doesn't Match":** the file is damaged, was exported from the original OpenFIRE firmware, or was made for another board. Set the pins again and export a new file; see [Saving the pin layout to a file](#saving-the-pin-layout-to-a-file).
- **The video scope stays on `WAIT`:** it is not receiving its player number from the gun. Check that TX and RX are crossed, that GND is connected and that **Scope UART RX** and **Scope UART TX** are assigned to the right pins in **Board Layout**; see [Video scope](#video-scope).
- **The video scope shows `NO SIGNAL`:** it is paired but the daemon sends no video. On Windows, tick **Screen capture on** in the menu of the daemon's icon, or let the capture start by itself in **Settings > Screen capture**; on Linux and macOS only games that send their video to the daemon are shown.

Some behaviours are limits of the system rather than faults: see [Known Limitations](#known-limitations).

## Known Limitations

- Wireless play needs an ESP32-S3 board; on RP2040 boards the firmware works by USB cable only.
- Up to four guns can play together; each gun playing wirelessly needs its own dongle, and the wireless pedal works only with a gun playing through the dongle.
- The firmware is installed through each device's own USB port, not through the dongle or over Wi-Fi.
- While the gun runs the offline WebApp (B held at startup), its USB serial port, and therefore MAMEHOOKER on that port, is not available until a normal restart.
- The configuration Apps of the original OpenFIRE project do not work with this firmware; use the WebApp or the compatible desktop App (see [Board Configuration](#board-configuration)).

<a id="technical-details--assorted-errata"></a>

## Force Feedback Programs and Multiplayer

### Serial Handoff (Mame Hooker) Mode

Force feedback programs talk to the gun through its USB serial port (or the dongle's), so start the gun normally (not in the offline WebApp mode) and close the WebApp before starting them.

When MAMEHOOKER, or a similar program, sends its start code, the gun hands control of the feedback to it. The board's LED and any *non-static* external NeoPixels turn a mid-intensity white to show it, until the game sends its own LED commands.

If you are new to MAMEHOOKER: **you need a compatible ini file for each game**, and **the gun's COM port must match the player number** (COM1 for P1, COM2 for P2, etc.). Set the COM port in the Windows Device Manager, or on Linux in the Wine registry of the prefix where the game and MAMEHOOKER run. Windows keeps the same COM port for the same gun, even through another USB port or its dongle. [The MAMEHOOKER wiki page explains everything step by step.](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/wiki/MAMEHOOKER_Documentation_EN) On Linux, to use the force feedback of native emulators (currently MAME, Flycast or their RetroArch cores), try [QMamehook](https://github.com/SeongGino/QMamehook).

### Multiple Guns and Multiplayer
To play with several guns on the same computer, assign each one a different player number in the WebApp: P1, P2, P3 or P4. This sets a different Product ID for each gun so programs such as RetroArch and TeknoParrot can distinguish them. You do not need to change the Vendor ID.

1. Connect one gun at a time to the WebApp and open **Gun Settings → TinyUSB Identifier**.
2. Choose the player with the **P1**–**P4** buttons: **P1** for the first gun, **P2** for the second, and so on. After a clean installation every gun is **P1**. **Advanced View** lets you enter a custom Product ID and name instead.
3. Save and restart the gun.

The player number also sets the Start and Select keys (P1: 1 and 5, P2: 2 and 6, P3: 3 and 7, P4: 4 and 8; a custom ID keeps the P1 keys), appears on the OLED displays, on the pedal LEDs and on the video scope, and is the number to use for the MAMEHOOKER COM port (COM1 for P1, COM2 for P2, etc.).

**Wireless play with several guns:** up to four guns can play wirelessly, each with **its own dongle** and, if you like, its own wireless pedal; each dongle pairs with one gun only. It does not matter which dongle a gun pairs with: the dongle takes on the identity of the gun (name, player number and USB serial number), so the computer always sees P1 as P1. Pairing and radio channels are automatic; there is nothing to set.

If you like, set up one gun at a time: plug in the first dongle, wait about 20 seconds, switch on the first pedal and then the first gun, then do the same for the next one. This way each dongle picks its channel taking into account the interference of the dongles and guns already in use, and each pedal pairs with the intended gun, since a pedal pairs with the first gun that looks for it.

---
### Questions or Issues?
For technical support and to join the discussion, see the [Community & Support section](../../README.md#community-support-english) on the project's home page.


---

<a id="versione-italiana"></a>

[Torna alla Home](../../README.md#versione-italiana) / [Lightgun Firmware](../README.md#versione-italiana) / **Manuale Operativo**

<p align="center">
  <a href="#english-version"><img src="../../docs/img/gb.png" width="20" alt="English"> English Version</a> &nbsp;•&nbsp; <a href="#versione-italiana"><img src="../../docs/img/it.png" width="20" alt="Italiano"> Versione Italiana</a>
</p>

# OpenFIRE - Il Manuale di utilizzo!

*... adattato per ESP32 dal progetto originale [OpenFIRE](https://github.com/TeamOpenFIRE/OpenFIRE-Firmware/blob/OpenFIRE-dev/OpenFIREmain/README.md).*

Questo manuale ti accompagna da una pistola con il firmware appena installato alla prima partita: posizionamento degli emettitori IR, configurazione, calibrazione e tutto quello che puoi fare dalla pistola mentre giochi.

## Indice:
 - [Configurazione Emettitori IR](#configurazione-emettitori-ir-italiano)
 - [Configurazione della Scheda](#configurazione-della-scheda-italiano)
   - [Configurazione con la WebApp](#configurazione-con-la-webapp)
   - [Ingressi normalmente chiusi (NC)](#ingressi-normalmente-chiusi-nc)
   - [Salvare il layout dei pin in un file](#salvare-il-layout-dei-pin-in-un-file)
   - [Modalità speciali all'avvio](#modalita-speciali-allavvio)
   - [Telecamera, display e impostazioni di avvio](#telecamera-display-e-impostazioni-di-avvio)
   - [Mirino video](#mirino-video)
 - [Prima Configurazione](#prima-configurazione-italiano)
 - [Manuale Operativo](#manuale-operativo-italiano)
   - [La prima partita](#la-prima-partita)
   - [Modalità di Funzionamento](#modalità-di-funzionamento-italiano)
   - [Pulsanti Predefiniti](#pulsanti-predefiniti-italiano)
   - [Pulsanti Predefiniti in Modalità Pausa](#pulsanti-predefiniti-in-modalità-pausa-hotkey-italiano)
   - [Controlli per il Menu di Pausa Semplificato](#controlli-per-il-menu-di-pausa-semplificato-italiano)
   - [Come Calibrare](#come-calibrare-italiano)
   - [Sensibilità della Telecamera IR](#sensibilità-della-telecamera-ir-italiano)
   - [Profili](#profili-italiano)
   - [Interruttori Software (Toggle)](#interruttori-software-toggle-italiano)
   - [Salvataggio delle Impostazioni nella Flash](#salvataggio-delle-impostazioni-nella-flash-italiano)
   - [Modalità di Test](#modalità-di-test-italiano)
 - [Problemi Comuni](#problemi-comuni-italiano)
 - [Limiti noti](#limiti-noti-italiano)
 - [Programmi di force feedback e multigiocatore](#dettagli-tecnici-e-note-varie-italiano)
   - [Modalità Serial Handoff (Mame Hooker)](#modalità-serial-handoff-mame-hooker-italiano)
   - [Più pistole e multigiocatore](#modifica-dell-id-usb-per-pistole-multiple-italiano)


<a id="configurazione-emettitori-ir-italiano"></a>

## Configurazione Emettitori IR

La pistola rileva il puntamento osservando quattro emettitori a infrarossi posizionati intorno allo schermo. Si possono disporre in due modi:

 - **Layout Square / rettangolare (consigliato):** due LED sopra e due sotto lo schermo, allineati su due colonne. Un rettangolo verticale lascia più libertà di movimento con una camera dal campo visivo stretto. Un rettangolo più largo, anche con i LED agli angoli, può migliorare la precisione quando tutti gli emettitori rimangono visibili. L'assistente di allineamento suggerisce una distanza fra i LED adatta alla tua configurazione. Evita un quadrato o un rettangolo quasi quadrato.
 - **Layout Diamond / a rombo:** un LED al centro di ciascun lato dello schermo (alto, basso, sinistra e destra), non agli angoli.

**Se sposti gli emettitori Square agli angoli dello schermo:** mantieni **Quadrato** (Square) selezionato nel profilo, calibra di nuovo e salva. Non serve scegliere tra rettangolo verticale e orizzontale: la disposizione viene riconosciuta durante la calibrazione.

Usa **emettitori IR da 940 nm per DFRobot/Wii** e **da 850 nm per PAJ7025R2/R3**. La lunghezza d'onda deve corrispondere alla telecamera: aumentare la sensibilità non rimedia a LED sbagliati o a un posizionamento scorretto.

Con una telecamera DFRobot/Wii e un piccolo monitor per PC bastano due barre sensore Wii, una sopra lo schermo e una sotto. Su una TV costruisci o acquista un set di LED IR ad alta potenza e disponili come barre sensore più grandi, sopra e sotto lo schermo.

La **WebApp OpenFIRE ESP32** ha un assistente di allineamento che mostra dove posizionare gli emettitori sul tuo schermo: aprilo con il pulsante **Allineamento Sensore** nella barra dei menu, oppure da ***Aiuto → Apri Assistente allineamento emettitori IR***.

Nell'assistente a schermo intero scegli formato e dimensioni dello schermo, camera ed eventuale lente aggiuntiva. All'apertura, la distanza di gioco parte dal minimo con un buon margine di movimento; cambiando le impostazioni o passando fra Square e Diamond, la distanza scelta rimane invariata. Puoi regolarla a passi di 10 cm, fino a 10 m, oppure premere **Imposta distanza minima ideale**, sotto il cursore, per ritrovarla in base alle scelte attuali. Se entro questo limite non si ottiene un buon margine, il pulsante imposta 10 m con il relativo avviso.

Le posizioni **Square** e le quote in centimetri si aggiornano con la distanza di gioco, privilegiando la precisione di mira e poi la visibilità dei LED. Aumentando la distanza, i LED restano fermi oppure si allontanano fra loro, quando la stima indica un vantaggio. Se sei troppo vicino per qualsiasi disposizione, l'assistente mostra la prima utilizzabile da più lontano; il colore ne descrive i limiti alla distanza che hai scelto. **Diamond** resta al centro dei quattro lati. Nascondi i controlli per vedere meglio i riferimenti di montaggio. L'assistente funziona anche senza pistola collegata e non ne modifica le impostazioni.

**Forza posizione legacy**, sotto il gruppo della distanza, blocca e attenua le impostazioni: Square usa il rapporto base/altezza fisso di 0,711, mentre Diamond resta al centro dei lati. Scegli Square o Diamond prima di attivarlo. Premi di nuovo il pulsante per ripristinare le tue scelte e il posizionamento automatico. Queste posizioni dei LED funzionano più che bene nella maggior parte delle situazioni, ma non sono ottimizzate per la tua postazione. La modalità legacy non valuta la copertura della camera e non suggerisce una distanza di gioco.

Il **verde** verifica quattro LED con la pistola dritta e almeno tre con rotazioni fino a 15° per lato, lasciando margine per spostarsi lateralmente e fare un piccolo passo avanti. L'**arancione** indica meno libertà di movimento; il **rosso** avvisa che alcuni LED possono uscire dalla vista anche con la pistola dritta. Le lenti aggiuntive usano il fattore indicato, combinato con il campo visivo nativo della camera. Sono stime geometriche, non una garanzia della portata di rilevamento. Verifica i quattro angoli nel test della camera IR. Puoi calibrare da più lontano e poi giocare alla distanza scelta senza spostare i LED; se invece li sposti, ripeti la calibrazione.

<table>
  <tr>
    <td valign="middle" width="33%">
      <a href="../docs/img/IR_Emitter_app_001.png">
        <img src="../docs/img/IR_Emitter_app_001.png">
      </a>
    </td>
    <td valign="middle" width="33%">
      <a href="../docs/img/IR_Emitter_app_002.png">
        <img src="../docs/img/IR_Emitter_app_002.png">
      </a>
    </td>
    <td valign="middle" width="33%">
      <a href="../docs/img/IR_Emitter_monitor.jpeg">
        <img src="../docs/img/IR_Emitter_monitor.jpeg">
      </a>
    </td>
  </tr>
</table>

<a id="configurazione-della-scheda-italiano"></a>

## Configurazione della Scheda

Tutto si configura con la **WebApp OpenFIRE ESP32**: pin e pulsanti, telecamera, profili di calibrazione, force feedback, oltre ai test degli ingressi, dei feedback e della telecamera IR. Puoi aprirla in due modi:

- **online**, dal browser di un computer con supporto Web Serial, come Chrome o Edge;
- **[offline](#configurazione-con-la-webapp)**, dalla WebApp contenuta nella pistola stessa. Funziona con qualsiasi browser attuale, compresi Firefox, Safari e i browser dei telefoni, e non richiede Internet.

Se preferisci un programma da installare o il tuo browser non supporta le WebApp, puoi scaricare un'App desktop compatibile, basata su quella del progetto OpenFIRE originale, dalla [pagina Tools](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-Tools/?lang=it) (raggiungibile anche dal [portale del progetto](https://alessandro-satanassi.github.io/OpenFIRE-ESP32/?lang=it)). Usa la sezione **OpenFIRE App CUSTOM per firmware ESP32 7.x**: le altre App di quella pagina, comprese quelle del progetto originale, non funzionano con questo firmware.

Mentre una pagina di configurazione è collegata, la pistola è in modalità configurazione e non funziona come mouse o controller. Salva le modifiche e attendi la conferma prima di scollegarla o spegnerla. Se un salvataggio non viene confermato, segui il messaggio mostrato, ricollegati e controlla le impostazioni: non darlo per riuscito.

<a id="configurazione-con-la-webapp"></a>

### Configurazione con la WebApp

**Online, da computer:**

1. Accendi la lightgun normalmente, senza tenere premuti pulsanti. Collega la sua porta USB OTG con un cavo dati, oppure inserisci il dongle wireless associato.
2. Apri la [WebApp](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebApp/?lang=it) con Chrome o Edge.
3. Fai clic su **Collega una lightgun** e scegli la porta seriale della lightgun (o del suo dongle). La pagina riconosce la versione del firmware e apre la WebApp della stessa versione.
4. Configura, calibra e prova la pistola, poi salva. Chiudi altre pagine di configurazione e programmi seriali che potrebbero usare la stessa porta.

**Offline, con la WebApp contenuta nella lightgun:**

Accendi la pistola tenendo premuto **B** per circa 2 secondi (vedi [Modalità speciali all'avvio](#modalita-speciali-allavvio)). Niente Internet e niente da scaricare.

- **Wi-Fi, anche da telefono:** collegati alla rete **OpenFIRE_Config**. Se compare una pagina di benvenuto, scegli di restare connesso anche senza Internet (su alcuni Android: la voce del menu per usare la rete così com'è). Poi apri il **browser normale**, non la finestra di benvenuto, e vai su **http://openfire.local/**, oppure su **http://192.168.4.1/** se questo indirizzo non funziona.
- **Cavo USB:** su un computer che supporta la rete via USB (NCM), collega direttamente la pistola e apri **http://192.168.7.1/** (può funzionare anche **http://openfire.local/**). Il Wi-Fi non serve.
- **Pistola a batteria:** tieni il dongle inserito e associato: senza cavo USB la pistola completa l'avvio, e attiva la rete **OpenFIRE_Config**, solo dopo essersi collegata al dongle. Per configurarla via Wi-Fi non serve il cavo USB. Quando colleghi la WebApp la pistola entra in modalità configurazione: il gioco normale è sospeso fino alla disconnessione.
- **Disconnetti:** **Disconnetti**, nella barra di stato, rimette la pistola nel gioco normale senza chiudere la pagina, e la pagina smette di collegarsi da sola; **Connetti** la collega di nuovo, senza porte da scegliere.
- **Porta seriale:** in questa modalità la porta seriale USB della pistola è sostituita dal collegamento di rete. La configurazione online e i programmi seriali come MAMEHOOKER non sono disponibili sulla porta USB della pistola finché non la riavvii normalmente. Il dongle mantiene la propria porta seriale, ma non usarla con un altro programma mentre la WebApp è collegata alla pistola.

Usa una sola pagina di configurazione alla volta. Al termine salva, chiudi la pagina e **riavvia la pistola senza tenere premuti pulsanti** per tornare al gioco normale.

<a id="ingressi-normalmente-chiusi-nc"></a>

### Ingressi normalmente chiusi (NC)

Pulsanti, pedali e interruttori sono normalmente aperti: collegano il loro pin a GND quando sono premuti o accesi. Un dispositivo **normalmente chiuso**, come l'interruttore del caricatore della Blamcon Vyper, fa il contrario. Per usarlo, in **Layout Scheda** della WebApp o dell'App desktop:

1. Spunta **Usa pin personalizzati**.
2. Attiva **Visualizza > Mostra Impostazioni Non Sicure**, poi spunta **Modifica ingressi NC** per mostrare le caselle **NC** accanto ai pin. Quando questa opzione è disattivata, sui pin invertiti compare solo la scritta **NC**. L'opzione non viene salvata: si disattiva a ogni connessione e quando disattivi **Mostra Impostazioni Non Sicure**, per evitare modifiche accidentali. Le inversioni già impostate vengono mantenute.
3. Spunta **NC** accanto all'ingresso, poi **Salva e invia impostazioni**.

La casella **NC** compare solo per pulsanti, pedali collegati alla pistola (non il pedale wireless) e gli interruttori Rumble, Solenoide e Autofire. L'inversione appartiene alla funzione, quindi la segue se la sposti su un altro pin. Se togli la funzione dal pin, la casella NC viene deselezionata. Con il layout predefinito della scheda (Usa pin personalizzati disattivato) nessun ingresso è invertito. L'inversione vale anche per le scorciatoie all'avvio (Grilletto + A, B).

Dopo il salvataggio controlla il risultato nella scheda **Gun Tests**: un pulsante si accende solo mentre è premuto e un interruttore è verde solo quando è acceso, qualunque sia il tipo di contatto.

<a id="salvare-il-layout-dei-pin-in-un-file"></a>

### Salvare il layout dei pin in un file

Con **Usa pin personalizzati** spuntato, **Layout Utente → Esporta layout personalizzato...** in **Layout Scheda** salva in un file l'assegnazione dei pin, caselle NC comprese. **Importa layout personalizzato...** la ricarica, per esempio dopo un'installazione pulita o su un'altra pistola con la stessa scheda. L'importazione sostituisce l'assegnazione dei pin e le caselle NC con quelle del file; poi controlla i pin e fai clic su **Salva e invia impostazioni**. La WebApp e l'App desktop usano gli stessi file.

Un file che non si può usare viene rifiutato e non viene cambiato nulla: **La scheda non corrisponde** di solito indica un file creato per un'altra scheda, **Errore di lettura del file** un file danneggiato o incompleto.

I file di layout esportati dal firmware OpenFIRE originale usano un formato diverso e non si possono importare (**Errore di lettura del file**): reimposta i pin in **Layout Scheda**, poi esporta un nuovo file.

<a id="modalita-speciali-allavvio"></a>

### Modalità speciali all'avvio

Tieni premuti i pulsanti **prima di accendere o riavviare** la pistola e mantienili per circa **2 secondi**, finché la modalità non parte. Queste scorciatoie richiedono una pistola che esegue già questo firmware, con i pulsanti mappati e funzionanti.

| Pulsanti tenuti premuti all'avvio | Risultato |
| --- | --- |
| Nessuno | Funzionamento normale. |
| **Grilletto + A** | Modalità aggiornamento firmware; sull'OLED, se presente, compare **Ready for firmware update**. Collega la porta USB OTG della pistola stessa e usa il [Web Flasher](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebFlasher/?lang=it). |
| **B** | WebApp offline via Wi-Fi e, con il cavo USB, via rete USB. Sull'OLED la barra superiore ha i colori invertiti e mostra un ingranaggio. |

Se tieni premute entrambe le combinazioni, ha la precedenza l'aggiornamento del firmware. **A e B sono i pulsanti della pistola, non il pulsante BOOT della scheda.** Su una scheda vuota, con un firmware precedente o quando le scorciatoie non funzionano, usa invece i pulsanti BOOT/RESET della scheda.

La scorciatoia non serve sempre: su una pistola in funzionamento normale il Web Flasher può portarla da solo in modalità aggiornamento, e lo stesso fa **Riavvia il microcontrollore in modalità aggiornamento firmware** nella scheda *Gun Tests* della WebApp. Dopo questo riavvio la porta seriale cambia: avvia di nuovo l'installazione e scegli la nuova porta. Il firmware non si può installare attraverso il dongle wireless o via Wi-Fi.

Per l'installazione scegli il file della tua **scheda e della sua variante flash/PSRAM**; la telecamera non conta. **Aggiornamento Base** conserva le impostazioni, **Installazione Pulita** cancella tutte le impostazioni e calibrazioni e scrive lo stesso firmware. Se sulla scheda c'era prima un altro firmware, è consigliata un'installazione pulita: annota prima le impostazioni, poi configura e calibra di nuovo.

### Telecamera, display e impostazioni di avvio

- **Telecamera:** in **Impostazioni Gun → Modello TELECAMERA** scegli **DFRobot SEN0158 / WiiCam**, **PixArt PAJ7025 R2** o **PixArt PAJ7025 R3** secondo la tua telecamera (attiva **Sblocca modifica TELECAMERA** se la scelta è bloccata). Poi assegna i suoi pin nel **Layout Scheda**: **SDA telecamera** e **SCL telecamera** per la DFRobot/Wii, oppure **SPI MISO**, **MOSI**, **SCK** e **CS telecamera** per le PixArt, oltre ad alimentazione e massa. Salva, e calibra di nuovo dopo aver cambiato telecamera, lente o posizione degli emettitori. L'ottica grandangolare della R3 aiuta quando si gioca vicino allo schermo; da sola non garantisce più precisione o portata. Dopo un'installazione pulita la telecamera impostata è **DFRobot SEN0158 / WiiCam**: con una PAJ7025R2 o R3 selezionala e imposta i suoi pin prima di calibrare, altrimenti la WebApp segnala **Errore dispositivo: Fotocamera non disponibile!**
- **Correzione parallasse (telecamera sotto il mirino):** nello stesso riquadro **Modello TELECAMERA**, anch'essa dietro **Sblocca modifica TELECAMERA**. Corregge la mira quando la telecamera è più in basso del mirino e giochi più vicino o più lontano dallo schermo rispetto a dove hai calibrato: senza, la mira sale quando ti allontani e scende quando ti avvicini. Lascia **0** se la telecamera è sulla linea del mirino. **Valore di partenza**, per ogni cm tra telecamera e mirino: circa **3** su un monitor da 27", circa **1,5** su una TV da 55" (valore esatto: cm tra telecamera e mirino × 100 / cm tra il LED in alto e quello in basso). **Regolazione fine**: calibra, allontanati fino a circa una volta e mezza quella distanza e mira un punto; cursore sopra il punto: aumenta il valore di 1, cursore sotto: diminuiscilo di 1. Calibra una volta ogni profilo dopo averla impostata.
- **Affinamento della lente della telecamera (facoltativo):** nello stesso riquadro **Modello TELECAMERA**, dietro **Sblocca modifica TELECAMERA**. Misura la lente della tua telecamera; utile soprattutto con la grandangolare PAJ7025 R3. Va fatto **prima** di calibrare, con il modello di telecamera già salvato. Premi **Affina lente...**: una finestra a schermo intero ti guida in tre passi, con una sola indicazione per volta sullo schermo: (1) muovi lentamente la pistola su tutto lo schermo finché ogni quadrato è verde; (2) porta il mirino bianco nel cerchio giallo, avvicinandoti o allontanandoti quando richiesto; (3) ruota la pistola sul suo asse, come per girare una chiave, verso un lato e, tenendola così, muovi lentamente il mirino finché quel lato diventa verde, poi fai lo stesso dall'altro lato. I passi già coperti vengono saltati; quando tutto è verde il calcolo parte da solo (**Esc** annulla in qualsiasi momento). Il risultato mostra i valori attuali accanto a quelli calcolati: **Applica** quando sono stati trovati valori migliori; **Tieni attuali** (consigliato) quando i valori calcolati non migliorano in modo sicuro quelli attuali; **Chiudi** quando non serve cambiare niente o non è stata trovata una modifica affidabile; **ERRORE** al posto dei valori calcolati quando il calcolo non riesce (**Ripeti**). Dopo aver applicato, **salva** e **calibra di nuovo ogni profilo che usi**. I valori appartengono alla telecamera, non a un profilo: scegliendo un altro modello di telecamera tornano i suoi valori predefiniti, e lo stesso fa **Valori predefiniti**. Dettagli: [correzione della lente, paragrafo 12](../lib/OpenFIREPosition/OpenFIRE-Lens-Correction-EN-IT.md#italiano).
- **Display OLED:** disattivato per impostazione predefinita. Attiva **Abilita Display OLED (SSD1306 128x64)** in **Impostazioni Gun → Periferiche I2C**, assegna nel **Layout Scheda** **SDA periferiche** e **SCL periferiche** ai pin a cui è collegato il display, poi salva e riavvia. Se il display resta spento, prova **Usa Indirizzo Dispositivo Alternativo**.
- **Modalità all'avvio:** scegli **Mouse assoluto** (predefinito), **Gamepad (stick destro)** o **Gamepad (stick sinistro)** in **Impostazioni Gun → Input / Output**, poi salva. È l'uscita usata al successivo avvio normale; puoi comunque cambiarla dalla modalità pausa, fino allo spegnimento, e un programma di force feedback o uno script possono cambiarla con i comandi seriali `M0x0` (mouse assoluto), `M0x1` (gamepad, stick destro) e `M0x1L` (gamepad, stick sinistro).
- **Pedale wireless** (**Impostazioni Gun → Input / Output**): attivalo solo se usi il pedale wireless e lascia non assegnati entrambi gli ingressi dei pedali cablati; altrimenti disattivalo, così la pistola non cerca un pedale a ogni avvio. Un pedale cablato mappato ha sempre la precedenza. Il pedale wireless funziona quando la pistola gioca tramite il dongle; con la pistola collegata al computer via cavo USB, usa un pedale cablato.
- **Risparmio energetico wireless** (**Impostazioni Gun → Input / Output → Risparmio energetico wireless, standby dopo:**): quando la pistola funziona a batteria e gioca tramite il dongle, risparmia la batteria entrando in standby.

  - **Impostazione:** la pistola entra in standby dopo il periodo di inattività selezionato, per esempio quando la appoggi. Scegli **5**, **15** (predefinito), **30** o **60 minuti**, oppure **Disabilitato** per tenerla sempre attiva. La modifica ha effetto dopo il salvataggio, senza riavviare. La pistola non va mai in standby con il cavo USB, mentre è collegata alla WebApp, in modalità pausa o durante la calibrazione.

  - **In standby:** la radio e il display OLED si spengono, rumble e solenoide restano fermi, e il LED RGB integrato della scheda (o, se presente, il primo LED della striscia NeoPixel esterna) lampeggia debolmente in ambra ogni 3 secondi.

  - **Risveglio:** **premi il grilletto**. La pistola si ricollega in un attimo allo stesso dongle, e questa pressione non arriva al gioco come sparo. Gli altri pulsanti e il pedale wireless non la risvegliano. Se il dongle non risponde più (computer spento, dongle scollegato o riavviato), la pistola riparte come all'accensione e lo cerca di nuovo.

- **Potenza di trasmissione wireless** (**Impostazioni Gun → Input / Output → Potenza di trasmissione wireless:**, visibile solo con **Visualizza > Mostra Impostazioni Non Sicure**): la potenza con cui la pistola trasmette al dongle e al pedale in modalità wireless. Scegli uno dei livelli che la radio dell'ESP32-S3 usa davvero: 2, 5, 7, 8,5, 11, 13, 14, 15, **16,5** (predefinito), 18 o 20 dBm. Più bassa consuma meno batteria ma riduce la portata; più alta aumenta la portata. Salva, poi riavvia la pistola: vale dal prossimo avvio. A batteria è anche la potenza della rete **OpenFIRE_Config**, che usa la stessa radio.

<a id="mirino-video"></a>

### Mirino video

L'**OpenFIRE Scope** è un display rotondo facoltativo montato sulla pistola come mirino: mostra il gioco ingrandito intorno al punto in cui miri. Il video arriva dal PC tramite uno **Scope Dongle** e l'**OpenFIRE Scope Daemon**; la pistola dà al mirino solo il numero di giocatore e quanto inclini la pistola, così l'immagine resta dritta. Come costruire lo scope e il suo dongle è spiegato nella [guida dello scope](../../scope/README.md#versione-italiana).

1. **Collegamento:** collega lo scope alla pistola con 4 fili: **5V** a 5V, **GND** a GND, il **GPIO 10** (TX) dello scope a un pin libero della pistola e il **GPIO 9** (RX) dello scope a un altro pin libero. TX va su RX e RX va su TX.
2. **Pin:** in **Layout Scheda**, assegna **UART RX SCOPE** al pin collegato al GPIO 10 dello scope e **UART TX SCOPE** al pin collegato al GPIO 9 dello scope. Salva e riavvia la pistola.
3. **Uso:** lo scope funziona sia con la pistola sul cavo USB sia tramite il dongle. Mostra lo stesso numero di giocatore della pistola (`P1`–`P4`, vedi [Più pistole e multigiocatore](#modifica-dell-id-usb-per-pistole-multiple-italiano)), e va in standby e si risveglia insieme alla pistola.
4. **Video:** inserisci uno Scope Dongle nel computer, poi scarica l'OpenFIRE Scope Daemon ed eseguilo: **[https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest)**. Cosa fare la prima volta e ogni volta che giochi, passo per passo: [Avvio rapido del mirino](../../scope/README.md#avvio-rapido).

<a id="prima-configurazione-italiano"></a>

## Prima Configurazione
Dopo una nuova installazione, o un'installazione pulita, la pistola non ha ancora una calibrazione: attende la prima e non muove il puntatore; il LED RGB della scheda, se presente, lampeggia in arancione.

1. Collega la pistola alla WebApp. Se il tuo cablaggio è diverso dal pinout predefinito, assegna almeno il *Grilletto* e il *Pulsante A* nel *Layout Scheda*; scegli la telecamera, prova i pulsanti nella scheda *Gun Tests*, poi salva.
2. Avvia la calibrazione con uno dei pulsanti *Calibra profilo* nella scheda *Profili di calibrazione*. Se preferisci calibrare dalla pistola, disconnetti l'App, riavvia normalmente e premi il grilletto per avviare la procedura (vedi [Come Calibrare](#come-calibrare-italiano)).
3. Dopo aver accettato la calibrazione nell'App, salva e attendi la conferma. La prima calibrazione eseguita dalla pistola, quando non ne è presente una salvata, viene memorizzata automaticamente dopo la conferma.

Se la telecamera non è disponibile (ad esempio perché è selezionato il modello sbagliato), premendo il grilletto la calibrazione non parte: correggi prima le impostazioni della telecamera nella WebApp.

<a id="manuale-operativo-italiano"></a>

## Manuale Operativo
La pistola funziona come un mouse a posizionamento assoluto: dove miri, va il puntatore. Con l'impostazione **Modalità all'avvio** puoi scegliere invece un'uscita gamepad, e un programma di force feedback come MAMEHOOKER può cambiarla durante il gioco (vedi [Modalità Serial Handoff](#modalità-serial-handoff-mame-hooker-italiano)). Puoi cambiarla anche dalla modalità pausa, fino allo spegnimento.

**Come il computer vede la pistola:** il computer riconosce la pistola, collegata direttamente o tramite dongle, come mouse a posizionamento assoluto, tastiera e gamepad USB: non servono driver; giochi ed emulatori la usano come un qualsiasi mouse o controller. La posizione viene aggiornata 209 volte al secondo, circa ogni 4,8 ms, sia via USB sia senza fili. Puoi verificarlo sul tuo computer con **Misura polling rate**, nella barra dei menù della WebApp e della sua pagina iniziale sul web (non nella pagina contenuta nella pistola, dove il browser non vede ogni report) o accanto alla Porta COM nell'App desktop: con la pistola non collegata all'App e in uscita mouse, continua a muoverla dentro il test; la media dovrebbe essere di circa 209 Hz. Per far reagire solenoide, rumble, LED e contatori dell'OLED agli eventi del gioco serve anche un programma di force feedback come MAMEHOOKER. Senza questo programma, il force feedback reagisce solo al grilletto.

I pulsanti in modalità pausa, e la combinazione per entrarci, agiscono quando rilasci l'ultimo pulsante della combinazione: così la pistola distingue una combinazione da una pressione singola.

Mentre la pistola è in pausa, e durante la calibrazione avviata dalla pistola, qualsiasi terminale seriale (il Monitor Seriale dell'IDE Arduino, *PuTTY*, *screen*...) mostra informazioni aggiuntive, come la sensibilità attuale della telecamera.

### La prima partita

Per una prima prova usa una sola pistola con l'uscita predefinita **Mouse Assoluto**:

1. Salva le impostazioni, disconnetti e chiudi l'App di configurazione. Se hai avviato la WebApp offline tenendo premuto B, riavvia la pistola senza tenere premuti pulsanti.
2. Mira sul desktop per controllare che il puntatore segua la tua mira, poi apri il gioco o l'emulatore.
3. Nelle impostazioni dei comandi del gioco abilita l'ingresso mouse/lightgun e seleziona la pistola per il puntamento del giocatore 1, se il gioco permette di scegliere il dispositivo. Associa il grilletto allo sparo e A/B alla ricarica o alle azioni richieste dal gioco. Per impostazione predefinita inviano rispettivamente i pulsanti sinistro, destro e centrale del mouse; vedi [Pulsanti Predefiniti](#pulsanti-predefiniti-italiano).
4. Prova puntamento e pulsanti nel gioco. Alcuni giochi hanno una propria calibrazione o richiedono una particolare modalità di ingresso: segui le loro istruzioni. Se il puntamento funziona sul desktop ma non nel gioco, controlla i comandi del gioco prima di ripetere la calibrazione della pistola.

**Prova la pistola con OpenFIRE ShootingGallery**

Dopo aver configurato e calibrato la pistola, salva le impostazioni e chiudi la WebApp. Puoi provarla con **OpenFIRE ShootingGallery**, un mini-gioco arcade creato appositamente per verificare il puntamento e lo sparo. Usa la modalità **Mouse assoluto**: con i pulsanti predefiniti, il grilletto spara e A ricarica.

[Gioca online o scarica il gioco per Windows, Linux e macOS](https://alessandro-satanassi.itch.io/openfire-shootinggallery) · [Guarda la demo](https://youtu.be/WzNxs4hhthE)

Per mirare e sparare non serve MAMEHOOKER. Puoi configurare in seguito il [force feedback comandato dal gioco](#modalità-serial-handoff-mame-hooker-italiano), se vuoi che rinculo, luci e contatori seguano la partita. Per più pistole vedi [Più pistole e multigiocatore](#modifica-dell-id-usb-per-pistole-multiple-italiano).

<a id="modalità-di-funzionamento-italiano"></a>

### Modalità di Funzionamento
Ogni profilo usa una di queste modalità:
1. **Normale** (**Normal**) - la posizione segue ogni frame della telecamera, senza medie.
2. **Media 1 frame** (**Averaging**) - la posizione è la media del frame attuale e di quello precedente.
3. **Media 2 frame** (**Averaging2**) - la posizione è una media ponderata del frame attuale e dei due precedenti.

Le modalità con media riducono un po' il tremolio senza aggiungere ritardo percepibile. Il porting ESP32 filtra già il tremolio da solo, quindi la modalità consigliata è **Normale** (**Normal**).

<a id="pulsanti-predefiniti-italiano"></a>

### Pulsanti Predefiniti
- **Grilletto (Trigger):** tasto sinistro del mouse
- **A:** tasto destro del mouse (con la modalità pulsanti 'fuori schermo', Start se premuto puntando fuori dallo schermo)
- **B:** tasto centrale del mouse (con la modalità pulsanti 'fuori schermo', Select se premuto puntando fuori dallo schermo)
- **C/Reload:** tasto mouse 4 / pulsante laterale 1 / Indietro
- **Pump Action (ricarica a pompa, es. Cabela's):** tasto destro del mouse
- **Start:** tasto 1 della tastiera
- **Select:** tasto 5 della tastiera
- **Su/Giù/Sinistra/Destra:** frecce direzionali della tastiera
- **Pedale:** tasto mouse 4 / pulsante laterale 1 / Indietro
- **Pedale alternativo:** tasto mouse 5 / pulsante laterale 2 / Avanti
- **C + Start:** tasto Esc della tastiera
- **Home:** entra in modalità pausa

La **Modalità pulsanti 'fuori schermo'** (**Impostazioni Gun → Input / Output**; in inglese *Low Buttons Mode*) è pensata per pistole con pochi pulsanti: quando è attiva, A e B premuti puntando fuori dallo schermo funzionano come Start e Select. Ogni pulsante si può rimappare nella scheda **Mappatura Pulsanti**.

**Stick analogico:** con **Stick analogico X** e **Stick analogico Y** assegnati in **Layout Scheda**, il riquadro **Stick Analogico** della scheda **Mappatura Pulsanti** sceglie se lo stick funziona come stick del gamepad, D-pad o frecce della tastiera. Se una direzione risulta invertita, per esempio spingendo in su il movimento va in giù, attiva **Inverti asse X** (sinistra/destra) o **Inverti asse Y** (su/giù) e salva; la scheda **Gun Tests** mostra subito il risultato.

**Entrare in modalità pausa:** premi **C + Select** (impostazione predefinita), il pulsante **Home** se lo hai, oppure, se la pausa con pressione prolungata è attiva, tieni premuti il grilletto e A **puntando fuori dallo schermo** (verso il pavimento va benissimo).

**Quale modalità di pausa è attiva?** Per impostazione predefinita la pistola usa la modalità di pausa **Hotkey**: una volta in pausa, ogni pulsante o combinazione elencata sotto esegue direttamente la sua funzione. Per usare invece il **Menu di Pausa Semplificato** (un elenco di opzioni da scorrere con i pulsanti, più comodo con un display OLED), attiva **Menu pausa semplice** in **Impostazioni Gun → UI e UX**. Per entrare in pausa con Grilletto + A serve **Abilita pausa con pressione prolungata** nello stesso gruppo, dove imposti anche il tempo di pressione. Salva dopo aver cambiato queste opzioni.

<a id="pulsanti-predefiniti-in-modalità-pausa-hotkey-italiano"></a>

#### Pulsanti Predefiniti in Modalità Pausa (Hotkey)
- **A, B, Start, Select:** seleziona un profilo.
- **Start + A:** modalità Normal (senza medie).
- **Start + B:** medie attive, passando da una modalità di media all'altra (un terminale seriale mostra quale).
- **B + Giù:** diminuisce la sensibilità della telecamera IR (un terminale seriale mostra il livello).
- **B + Su:** aumenta la sensibilità della telecamera IR (un terminale seriale mostra il livello).
- **C/Reload:** esce dalla modalità pausa.
- **Sinistra:** attiva/disattiva il rumble *(solo senza interruttore fisico per il rumble)*.
- **Destra:** attiva/disattiva il solenoide *(solo senza interruttore fisico per il solenoide)*.
- **Grilletto:** avvia la calibrazione.
- **Start + Select:** salva le impostazioni nella memoria della pistola.
- **Select + Su / Select + Giù:** modalità di uscita successiva / precedente (Mouse assoluto, Gamepad stick destro, Gamepad stick sinistro). La riga in alto del display OLED e il LED mostrano la nuova modalità (verde: mouse, blu: stick destro, azzurro: stick sinistro); vale fino allo spegnimento e non viene salvata.

<a id="controlli-per-il-menu-di-pausa-semplificato-italiano"></a>

#### Controlli per il Menu di Pausa Semplificato
- **A o Su:** sposta il cursore in su
- **B o Giù:** sposta il cursore in giù
- **Grilletto:** seleziona l'opzione
- **C:** esce dalla modalità pausa
  - *Tenendo premuto A o B per metà del tempo di pausa con pressione prolungata (poco più di un secondo con i 2,5 secondi predefiniti) si esce anche dal menu.*

Le opzioni, dalla prima all'ultima, prima che l'elenco ricominci:
* **Calibrate** - calibra il profilo corrente (sempre la prima opzione)
* **Profile Select** - cambia profilo (sottomenu)
  * Scegli il profilo 1-4 con i pulsanti di navigazione e il grilletto, oppure premi C per tornare indietro.
* **Output Mode** - modalità di uscita (sottomenu)
  * Scegli Mouse assoluto (Absolute Mouse), Gamepad stick destro (Gamepad Right Stick) o Gamepad stick sinistro (Gamepad Left Stick) con i pulsanti di navigazione e il grilletto, oppure premi C per tornare indietro. La modalità in uso è segnata con un asterisco. Vale fino allo spegnimento e **Save Gun Settings** non la memorizza: la modalità all'avvio si imposta nella WebApp.
* **Save Gun Settings** - salva le impostazioni nella memoria della pistola
* **Rumble Toggle** - attiva/disattiva il rumble *(quando il rumble è abilitato e non c'è l'interruttore fisico)*
* **Solenoid Toggle** - attiva/disattiva il solenoide *(quando il solenoide è abilitato e non c'è l'interruttore fisico)*
* **Send Escape Keypress** - invia il tasto Esc al PC

<a id="come-calibrare-italiano"></a>

### Come Calibrare

La calibrazione insegna alla pistola dove sono i bordi del tuo schermo, così il puntatore arriva esattamente dove miri. Ogni profilo ha la sua calibrazione; ripetila dopo aver spostato gli emettitori o cambiato telecamera o lente.

**Prima di iniziare:** mettiti di fronte al centro dello schermo, alla tua solita distanza di gioco (ma non più vicino della distanza qui sotto), tieni la pistola dritta senza ruotarla attorno alla canna e mira con cura a ogni bersaglio.

**Distanza:** mentre calibri, la telecamera deve vedere tutti e quattro gli emettitori anche quando miri ai bordi e agli angoli dello schermo: più vicino di così i tiri ai bordi vengono rifiutati. La tabella indica la distanza minima dallo schermo, con circa il 10% di margine, nel caso peggiore (emettitori agli angoli dello schermo, oppure al centro dei suoi lati con Diamond). Se giochi più vicino, calibra da questa distanza e poi avvicinati: la pistola si adatta alla distanza, solo vicino ai bordi lavora con meno emettitori in vista. Se non puoi calibrare da questa distanza, usa la [calibrazione tollerante](#calibrazione-tollerante-italiano) della WebApp.

| Schermo 16:9 | DFRobot / Wii | PixArt PAJ7025 R2 | PixArt PAJ7025 R3 |
| --- | --- | --- | --- |
| 24" | 2,0 m | 1,8 m | 0,6 m |
| 32" | 2,7 m | 2,3 m | 0,8 m |
| 43" | 3,6 m | 3,2 m | 1,1 m |
| 55" | 4,6 m | 4,0 m | 1,4 m |
| 65" | 5,5 m | 4,8 m | 1,6 m |
| 75" | 6,3 m | 5,5 m | 1,8 m |

Per qualsiasi altro schermo: la sua larghezza × 3,8 (DFRobot / Wii), × 3,3 (PAJ7025 R2), × 1,1 (PAJ7025 R3, dai dati nominali della sua lente).

Puoi calibrare dalla WebApp (o dall'App desktop), che ti guida e controlla gli emettitori IR a ogni tiro, oppure direttamente dalla pistola.

**Dalla WebApp o dall'App desktop**

Apri la scheda *Profili di calibrazione* e fai clic sul pulsante *Calibra profilo* del profilo che vuoi. Una finestra a schermo intero mostra dieci bersagli uno dopo l'altro: centro, bordo superiore, bordo inferiore, bordo sinistro, bordo destro, i quattro angoli (in alto a destra, in basso a destra, in basso a sinistra, in alto a sinistra) e di nuovo centro. Spara a ogni bersaglio con il grilletto. Gli angoli misurano anche come sono messi gli emettitori attorno allo schermo e correggono piccole differenze nel loro posizionamento.

- **Colore del mirino:** verde quando la telecamera vede bene tutti e quattro gli emettitori, il momento migliore per sparare; arancione quando un emettitore è debole (il tiro viene accettato, ma un emettitore più luminoso dà una mira più stabile); rosso quando un emettitore non viene rilevato.
- **Tiri rifiutati:** finché il mirino è rosso il tiro viene rifiutato e la finestra spiega il motivo. Riporta in vista l'emettitore mancante (allontanati se ai bordi dello schermo esce dalla vista), oppure controlla l'emettitore, la distanza e la [sensibilità della telecamera](#sensibilità-della-telecamera-ir-italiano), poi spara di nuovo. Può succedere anche con il mirino verde, se un emettitore sparisce per un istante: tieni la mira ferma e spara di nuovo.
- **Lightgun troppo ruotata:** un tiro viene rifiutato anche quando la pistola è ruotata attorno alla canna oltre circa 15 gradi con uno schermo 16:9 (18 con 4:3), ben prima che possa confondere gli emettitori, e la finestra della WebApp lo segnala. Tieni la pistola dritta e spara di nuovo.
- **Riquadro LED IR**, in basso a destra: i quattro emettitori nella loro disposizione (Square o Diamond), ognuno con la stessa scala di colori del mirino; il mirino prende il colore del più debole. Un emettitore non rilevato è un cerchio rosso tratteggiato con una X rossa.
- **Avanzamento:** dieci pallini sopra il titolo indicano a quale bersaglio sei. Un breve lampo bianco sul mirino conferma il tiro accettato; poi il bersaglio scorre veloce al punto successivo. In questo momento la calibrazione non è ancora salvata.
- **Legenda**, in basso a sinistra: spiega l'intensità del segnale, la dimensione dei punti IR e il simbolo di emettitore non rilevato.

Dopo l'ultimo bersaglio la finestra passa alla verifica del puntamento: mira in vari punti dello schermo, soprattutto ai bordi e agli angoli, e controlla che il puntatore resti sulla tua linea di mira. Premi il grilletto per accettare, A o B per ripetere la calibrazione, oppure C per uscire senza modifiche (nella WebApp funziona anche il tasto ESC della tastiera). Poi **salva**.

<p align="center">
  <img src="../docs/img/webapp_calibration_ir.png" alt="Calibrazione nella WebApp: mirino rosso, riquadro con i quattro emettitori di cui uno non visto e il messaggio di tiro rifiutato perché la telecamera non vede tutti e quattro gli emettitori IR" width="70%">
</p>

<a id="calibrazione-tollerante-italiano"></a>
**Calibrazione tollerante**

Se non puoi allontanarti abbastanza e i tiri ai bordi continuano a essere rifiutati, prima di iniziare spunta **Calibrazione tollerante** sotto i pulsanti *Calibra profilo*. È disattivata a ogni apertura della WebApp, così la calibrazione standard resta quella predefinita.

- **Cosa accetta:** i due tiri al centro richiedono ancora tutti e quattro gli emettitori. Ai quattro bordi bastano due emettitori in vista (di solito i due dal lato a cui miri), agli angoli anche meno. Gli emettitori fuori vista vengono ricostruiti dall'ultima forma completa vista.
- **Colore del mirino:** ai bordi, con meno di due emettitori visti il mirino diventa rosso; altrimenti il suo colore indica l'intensità del segnale, come nella calibrazione standard (anche un emettitore molto debole può renderlo rosso). In un angolo con meno di due emettitori diventa invece grigio: puoi sparare e proseguire lo stesso, ma quell'angolo non entra nel calcolo.
- **Controlli che restano attivi:** ai bordi, con almeno due emettitori in vista, un tiro viene rifiutato quando la pistola è troppo ruotata attorno alla canna, quando la mira è ancora lontana dal bersaglio (*mira al bersaglio prima di sparare*) o quando la posizione non è ancora stata aggiornata (*tieni la mira sul bersaglio e spara di nuovo*; `HOLD AIM STEADY` sul display OLED). Se uno di questi rifiuti persiste mentre miri al bersaglio, mira per un attimo verso il centro dello schermo, finché la camera vede almeno tre emettitori, poi torna al bersaglio (*se persiste, mira un attimo verso il centro, poi torna sul bersaglio*). Un tiro a un angolo non viene mai rifiutato: con meno di due emettitori, o quando uno di questi controlli non è superato, viene accettato, ma quell'angolo non entra nel calcolo. Non riconoscono invece un piccolo scostamento dal bersaglio: mira con cura a ognuno.
- **Precisione:** quando la telecamera vede almeno due emettitori anche agli angoli, il risultato è di solito molto vicino alla calibrazione standard. Con meno angoli misurati la calibrazione dispone di meno informazioni e può risultare meno precisa. Se i dati non bastano, la schermata di verifica mostra *Calibrazione non completata*: premi A o B e ripetila, tenendo la mira ferma prima di ogni tiro e, se serve, allontanandoti un po'.

Usala solo quando la calibrazione standard non si riesce a completare dalla tua posizione di gioco: quando si riesce, quella standard resta la più precisa.

**Dalla pistola**

Al primo avvio dopo una nuova installazione o un'installazione pulita, premi il grilletto una volta per avviare la procedura. Questa prima pressione non è un tiro di calibrazione: seguono **dieci tiri sui bersagli** (centro, alto, basso, sinistra, destra, i quattro angoli partendo da in alto a destra in senso orario, centro), poi una pressione del grilletto per confermare la verifica del puntamento. Per le calibrazioni successive entra in pausa e seleziona il profilo come descritto sotto. La calibrazione dalla pistola è sempre quella standard.

1. Seleziona il profilo da calibrare, con A/B/Start/Select nella modalità pausa Hotkey o dal Menu di Pausa Semplificato, e premi il grilletto.
2. Mira al centro dello schermo e premi il grilletto mantenendo la mira ferma.
3. Il cursore si sposta sui quattro bordi uno dopo l'altro: alto, basso, sinistra e destra. Su ogni bordo descrive un piccolo cerchio che tocca il bordo: spara **al punto in cui il cerchio tocca il bordo dello schermo**, non al centro del cerchio.
4. Poi il cursore si sposta sui quattro angoli uno dopo l'altro: in alto a destra, in basso a destra, in basso a sinistra e in alto a sinistra. Su ogni angolo il piccolo cerchio tocca i due bordi: spara **all'angolo esatto dello schermo**, dove i due bordi si incontrano, non al centro del cerchio.
5. Quando il cursore torna al centro, mira al centro del suo piccolo cerchio e spara.
6. La nuova calibrazione viene applicata, così puoi verificarla: mira ai bordi e agli angoli e controlla che il puntatore resti sulla tua linea di mira.
   - Premi il grilletto per accettare la calibrazione.
   - Premi A o B per ricominciare dal passo 2.
   - Premi C/Reload in qualsiasi momento, oppure A/B prima della verifica finale, per annullare e mantenere la calibrazione precedente. Durante la primissima calibrazione dopo un'installazione pulita i pulsanti non la annullano; nella WebApp il tasto ESC chiude comunque la finestra di calibrazione.

Con un display OLED, lo schermo sotto la barra di stato ti guida: una piccola TV con un mirino mostra dove si trova il bersaglio corrente sul monitor, insieme al passo (da **1/10** a **10/10**), al bersaglio (`CORNER` per i quattro angoli) e a `SHOOT`. Alla fine mostra `CHECK AIM`, `TRIGGER: CONFIRM` e `A/B: REPEAT`. I punti bianchi sul display sono le posizioni degli emettitori seguite dalla pistola; alcune possono essere stimate, quindi quattro punti non garantiscono che la telecamera veda davvero tutti e quattro gli emettitori. I controlli dettagliati sugli emettitori (colore del mirino, riquadro LED IR) sono disponibili solo nelle finestre della WebApp e dell'App desktop, ma anche dalla pistola un tiro su un bersaglio viene rifiutato quando la telecamera non vede tutti e quattro gli emettitori o quando la pistola è troppo ruotata attorno alla canna: per qualche secondo la riga in alto del display mostra `LED NOT SEEN` o `HOLD GUN UPRIGHT` al posto del profilo. Riporta in vista l'emettitore (allontanati se ai bordi dello schermo esce dalla vista) o tieni la pistola dritta, poi spara di nuovo.

La prima calibrazione eseguita dalla pistola, quando non ne è presente una salvata, viene **memorizzata automaticamente** alla conferma. Una calibrazione avviata dalla pausa resta attiva solo fino allo spegnimento: **salvala**, con Start + Select nella modalità pausa Hotkey, con Save Settings nel Menu di Pausa Semplificato, oppure dalla WebApp. Altrimenti al riavvio viene ripristinata la calibrazione salvata in precedenza.

<a id="sensibilità-della-telecamera-ir-italiano"></a>

### Sensibilità della Telecamera IR
La sensibilità della telecamera si regola per ogni profilo. Tienila il più alta possibile: troppo bassa e il puntatore perde precisione, troppo alta e la telecamera può rilevare riflessi che fanno saltare il puntatore. Il valore migliore dipende dalla tua installazione: luminosità degli emettitori, distanza, lente della telecamera e superfici lucide vicine.

- **Troppo bassa:** il puntatore si muove a scatti, come se avesse una bassa risoluzione. Se succede con la sensibilità al massimo, gli emettitori non sono abbastanza luminosi.
- **Troppo alta:** il puntatore salta in modo irregolare. Se succede solo mirando a certe zone dello schermo, la telecamera vede un riflesso. Abbassa la sensibilità di un livello o, meglio, elimina o copri la superficie riflettente.

Il test IR della WebApp (vedi [Modalità di Test](#modalità-di-test-italiano)) mostra ogni punto IR che la telecamera vede, con la sua dimensione e luminosità, e rende facile trovare i riflessi.

<a id="profili-italiano"></a>

### Profili
La pistola ha 4 profili di calibrazione, ognuno con la propria calibrazione, modalità di funzionamento, sensibilità della telecamera IR e layout IR. Scegline uno dalla modalità pausa con il suo pulsante (A/B/Start/Select) o dal sottomenu dei profili del Menu di Pausa Semplificato. La scheda **Profili di calibrazione** della WebApp mostra e modifica tutte le impostazioni dei profili, comprese **Sensibilità** e **Modalità**, che in modalità pausa vengono indicate solo su un terminale seriale. Salva dopo averle cambiate.

<a id="interruttori-software-toggle-italiano"></a>

### Interruttori Software (Toggle)
Quando non c'è un interruttore fisico, rumble e solenoide si attivano e disattivano dalla modalità pausa (il LED integrato della scheda mostra il colore):
- **D-Pad Sinistra: Rumble** (salmone) - quando si attiva, il motore gira per un istante.
- **D-Pad Destra: Solenoide** (giallo) - quando si attiva, il solenoide scatta per un istante.

Il Menu di Pausa Semplificato ha le stesse opzioni. Lo stato viene conservato quando salvi e ripristinato all'avvio successivo.

<a id="salvataggio-delle-impostazioni-nella-flash-italiano"></a>

#### Salvataggio delle Impostazioni nella Flash
Calibrazioni, impostazioni dei profili e opzioni della pistola come la mappatura dei pin e l'intensità del rumble si salvano nella memoria della pistola con **Start + Select** nella modalità pausa Hotkey, con Save Settings nel Menu di Pausa Semplificato, oppure salvando nella WebApp e attendendo la conferma. Il profilo selezionato al momento del salvataggio diventa quello usato all'avvio successivo; le impostazioni della pistola (pin, force feedback, ecc.) valgono per *tutti i profili*. Nella WebApp e nell'App desktop **Salva e invia impostazioni** pulsa finché ci sono modifiche non salvate.

<a id="modalità-di-test-italiano"></a>

#### Modalità di Test
La scheda *Gun Tests* della WebApp mostra gli ingressi in tempo reale mentre la pistola è collegata. Un riquadro diventa rosso mentre premi il suo pulsante, e il riquadro **Stick Analogico** mostra dove punta lo stick. La riga **Switch** mostra gli interruttori Rumble, Solenoide e Autofire: verde quando l'interruttore è acceso, grigio quando è spento, tratteggiato quando non ha un pin assegnato. Pulsanti e interruttori tengono conto dell'impostazione **NC**, quindi un contatto normalmente chiuso appare come uno normalmente aperto. Se è montato un TMP36, la temperatura è mostrata accanto agli interruttori.

Il test della telecamera IR mostra i punti IR come li vede la telecamera. Aprilo dalla scheda *Gun Tests* della WebApp con **Apri Tester telecamera IR...**. Serve per allineare la telecamera durante la costruzione, per verificare che tutti e quattro gli emettitori siano seguiti e per trovare i riflessi. Il test usa le impostazioni memorizzate nella pistola, quindi salva le modifiche al layout IR o alla sensibilità prima di aprirlo; la forma che unisce i punti (un rettangolo per Square, un rombo per Diamond) segue il layout del profilo corrente.

Ogni cerchio degli emettitori mostra ciò che la telecamera misura:
- **Dimensione:** segue la grandezza della macchia di luce. Se ti allontani dallo schermo si riduce solo di poco, perché dipende soprattutto dalla luminosità del LED e dall'ottica della telecamera.
- **Riempimento:** più intenso al centro e sfumato verso il bordo. Un cerchio pieno è un LED luminoso e ben rilevato; uno quasi vuoto è un LED debole, vicino al limite di rilevamento.
- **Cerchio tratteggiato con una X rossa:** la telecamera non vede quell'emettitore; la sua posizione è solo stimata.

Il mirino grigio indica dove punta la pistola e il cerchio rosso il centro dei quattro emettitori. La legenda in basso a sinistra spiega ogni simbolo e sottolinea il layout in uso. Verde e ciano servono solo a distinguere gli emettitori: non dicono nulla sulla qualità del segnale.

<p align="center">
  <img src="../docs/img/webapp_ir_test.png" alt="Test della telecamera IR nella WebApp: tre emettitori visti, con cerchi di dimensione e luminosità diverse, e un emettitore non rilevato, segnato con una X rossa" width="70%">
</p>

La prova puntamento controlla insieme la mira, i pulsanti e il rinculo, su una griglia a schermo intero con nove bersagli (centro, metà dei bordi e angoli). Aprila dalla scheda *Gun Tests* con **Apri Prova puntamento...**, accanto al tester della telecamera IR, nella WebApp o nell'App desktop. Come il test della telecamera IR, la mira usa le impostazioni memorizzate nella pistola, mentre solenoide e rumble seguono le opzioni dell'App, comprese le modifiche non ancora salvate. Il mirino rosso segue il punto in cui mira la pistola con la calibrazione del profilo corrente: diventa arancione quando la telecamera vede solo due o tre emettitori e la mira è stimata, e si attenua con *Emettitori IR non visti* o *Puntamento non disponibile* quando la mira non è utilizzabile, ad esempio subito dopo che gli emettitori sono usciti dalla vista. **FUORI SCHERMO** compare quando la pistola punta fuori dallo schermo. Il grilletto fa lampeggiare il mirino, lascia un segno che svanisce in due secondi (solo quando la mira è valida) e aziona il solenoide, oppure il rumble, se attivo, quando il solenoide è disattivato; gli altri pulsanti mostrano il loro nome intorno al mirino. **H** nasconde la riga dei tasti, **F** disattiva e riattiva il rinculo, **Esc** chiude la prova.

<a id="problemi-comuni-italiano"></a>

## Problemi Comuni

- **Dopo l'installazione la pistola non fa nulla e il puntatore non si muove:** una pistola nuova o dopo un'installazione pulita attende la prima calibrazione (il LED RGB della scheda, se presente, lampeggia in arancione). Premi il grilletto per calibrare, oppure calibra dalla WebApp; vedi [Prima Configurazione](#prima-configurazione-italiano).
- **La WebApp non trova la porta della pistola:** usa un cavo USB **dati** (alcuni cavi servono solo per la ricarica) e Chrome o Edge su computer; gli altri browser possono usare la [WebApp offline](#configurazione-con-la-webapp), e per un browser troppo vecchio per entrambe vedi l'App desktop in [Configurazione della Scheda](#configurazione-della-scheda-italiano). Sulle schede con due connettori USB usa quello collegato all'USB dell'ESP32-S3 (OTG): sulla DevKitC-1, vista dall'alto con i connettori rivolti lontano da te, è quello a destra, davanti al LED NeoPixel integrato (l'immagine della scheda nella sezione **Layout Scheda** della WebApp lo indica come **USB OTG**). Chiudi le altre pagine della WebApp, i monitor seriali e MAMEHOOKER, che possono tenere occupata la porta. Se la pistola è stata avviata tenendo premuto **B**, la sua porta seriale è sostituita dalla rete della WebApp offline: riavvia senza tenere premuti pulsanti.
- **Messaggio della WebApp "Errore dispositivo: Fotocamera non disponibile!":** dopo un'installazione pulita la telecamera impostata è **DFRobot SEN0158 / WiiCam**. Con una PAJ7025R2 o R3 selezionala in **Impostazioni Gun → Modello TELECAMERA**, imposta i suoi pin nel **Layout Scheda**, poi salva e riavvia. Altrimenti controlla l'alimentazione della telecamera e che i suoi fili non siano invertiti né assegnati ad altre funzioni.
- **Nessun punto IR nel test, o ne manca qualcuno:** controlla che gli emettitori siano accesi e adatti alla telecamera (940 nm per DFRobot/Wii, 850 nm per PAJ7025R2/R3), che la telecamera veda tutta la disposizione e che la sensibilità non sia troppo bassa. Salva la sensibilità prima di aprire il test.
- **La calibrazione non passa al bersaglio successivo:** nella WebApp o nell'App desktop (mirino rosso) e dalla pistola (`LED NOT SEEN` sul display) un tiro su un bersaglio viene rifiutato finché la telecamera non vede tutti e quattro gli emettitori. Nel riquadro LED IR, un emettitore segnato con una X rossa deve tornare in vista (allontanati se ai bordi dello schermo esce dalla vista); controlla anche quell'emettitore, la distanza e la [sensibilità della telecamera](#sensibilità-della-telecamera-ir-italiano). Un tiro viene rifiutato anche quando la pistola è troppo ruotata attorno alla canna (`HOLD GUN UPRIGHT` sul display): tienila dritta. Se non puoi allontanarti abbastanza, usa la [calibrazione tollerante](#calibrazione-tollerante-italiano) della WebApp. Vedi [Come Calibrare](#come-calibrare-italiano).
- **Il puntatore non segue il mirino della pistola:** calibra di nuovo stando di fronte al centro dello schermo, senza ruotare la pistola, e controlla che il profilo usi il layout IR giusto (**Quadrato** / Square o **Rombo** / Diamond).
- **Il puntatore salta o trema:** di solito è un riflesso o un'altra sorgente di luce (finestra, lampada, superficie lucida) vista come un punto IR in più. Cercalo nel [test IR](#modalità-di-test-italiano), eliminalo o coprilo, oppure riduci la [sensibilità della telecamera](#sensibilità-della-telecamera-ir-italiano). Calibra di nuovo dopo aver spostato gli emettitori.
- **La pistola non si associa al dongle:** inserisci prima il dongle e attendi circa 20 secondi, poi accendi la pistola senza il cavo USB collegato al computer (con il cavo usa il collegamento USB). Dopo aver scollegato o riavviato il dongle, spegni la pistola e il pedale wireless, se utilizzato. Attendi che il dongle sia pronto per l'associazione, poi accendi prima il pedale (se utilizzato) e infine la pistola. Usa un dongle per ogni pistola, con firmware della stessa release per lightgun e dongle ([guida dongle](../../dongle/README.md#versione-italiana)).
- **Dopo un po' la pistola non risponde e il suo LED lampeggia debolmente in ambra:** è in standby per il risparmio energetico wireless. Premi il grilletto per riprendere. Per cambiare il tempo o disattivarlo, vedi **Risparmio energetico wireless** in [Telecamera, display e impostazioni di avvio](#telecamera-display-e-impostazioni-di-avvio).
- **Il pedale wireless non viene trovato:** funziona solo con una pistola che gioca tramite il dongle. Attiva **Pedale wireless**, lascia non assegnati entrambi gli ingressi dei pedali cablati e salva; accendi il pedale prima della pistola. Dopo aver riavviato il pedale, riavvia anche la pistola.
- **Il display OLED resta spento:** è disattivato per impostazione predefinita; attivalo come spiegato in [Telecamera, display e impostazioni di avvio](#telecamera-display-e-impostazioni-di-avvio).
- **La temperatura letta è troppo alta** (ad esempio circa 90 °C a temperatura ambiente): collega il TMP36 alla scheda con un proprio filo di massa, non condiviso con la telecamera ([consiglio di cablaggio](../README.md#moduli-opzionali)).
- **Il collegamento wireless si interrompe o ha poca portata:** lascia libera una piccola area intorno all'antenna della scheda della pistola, senza fili sopra o a ridosso e senza metallo che la copra ([consiglio sull'antenna](../README.md#componenti-obbligatori-essenziali)); lo stesso vale per un dongle o un pedale autocostruiti. Usa inoltre fili di alimentazione del solenoide di almeno 24 AWG, perché fili più sottili possono causare disconnessioni.
- **Un pulsante risulta sempre premuto, o un interruttore funziona al contrario:** probabilmente ha un contatto normalmente chiuso (NC). Spunta **NC** accanto al suo pin; vedi [Ingressi normalmente chiusi (NC)](#ingressi-normalmente-chiusi-nc). La scheda **Gun Tests** mostra ogni ingresso come lo legge la pistola.
- **L'importazione di un file di layout dà "Errore di lettura del file" o "La scheda non corrisponde":** il file è danneggiato, è stato esportato dal firmware OpenFIRE originale o è stato creato per un'altra scheda. Reimposta i pin ed esporta un nuovo file; vedi [Salvare il layout dei pin in un file](#salvare-il-layout-dei-pin-in-un-file).
- **Il mirino video resta su `WAIT`:** non riceve il numero di giocatore dalla pistola. Controlla che TX e RX siano incrociati, che il GND sia collegato e che **UART RX SCOPE** e **UART TX SCOPE** siano assegnati ai pin giusti in **Layout Scheda**; vedi [Mirino video](#mirino-video).
- **Il mirino video mostra `NO SIGNAL`:** è abbinato ma il demone non manda video. Su Windows spunta **Cattura dello schermo attiva** nel menu dell'icona del demone, oppure fai partire la cattura da sola in **Impostazioni > Cattura dello schermo**; su Linux e macOS si vedono solo i giochi che mandano il loro video al demone.

Alcuni comportamenti sono limiti del sistema e non guasti: vedi [Limiti noti](#limiti-noti-italiano).

<a id="limiti-noti-italiano"></a>

## Limiti noti

- Il gioco senza fili richiede una scheda ESP32-S3; sulle schede RP2040 il firmware funziona solo via cavo USB.
- Possono giocare insieme fino a quattro pistole; ogni pistola senza fili richiede il proprio dongle, e il pedale wireless funziona solo con una pistola che gioca tramite il dongle.
- Il firmware si installa dalla porta USB di ciascun dispositivo, non tramite il dongle o via Wi-Fi.
- Mentre la pistola esegue la WebApp offline (B premuto all'avvio), la sua porta seriale USB, e quindi MAMEHOOKER su quella porta, non è disponibile fino a un riavvio normale.
- Le App di configurazione del progetto OpenFIRE originale non funzionano con questo firmware; usa la WebApp o l'App desktop compatibile (vedi [Configurazione della Scheda](#configurazione-della-scheda-italiano)).

<a id="dettagli-tecnici-e-note-varie-italiano"></a>

## Programmi di force feedback e multigiocatore

<a id="modalità-serial-handoff-mame-hooker-italiano"></a>

### Modalità Serial Handoff (Mame Hooker)

I programmi di force feedback comunicano con la pistola attraverso la sua porta seriale USB (o quella del dongle): avvia quindi la pistola normalmente (non nella modalità WebApp offline) e chiudi la WebApp prima di avviarli.

Quando MAMEHOOKER, o un programma simile, invia il suo codice di avvio, la pistola gli passa il controllo dei feedback. Il LED della scheda e gli eventuali NeoPixel esterni *non statici* diventano bianchi a media intensità per segnalarlo, finché il gioco non invia i propri comandi ai LED.

Se è la prima volta che usi MAMEHOOKER: **serve un file ini compatibile per ogni gioco** e **la porta COM della pistola deve corrispondere al numero del giocatore** (COM1 per P1, COM2 per P2, ecc.). Imposta la porta COM in Gestione dispositivi di Windows, oppure su Linux nel registro di Wine del prefisso in cui girano il gioco e MAMEHOOKER. Windows mantiene la stessa porta COM per la stessa pistola, anche con un'altra porta USB o tramite il suo dongle. [La pagina wiki su MAMEHOOKER spiega tutto passo per passo.](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/wiki/MAMEHOOKER_Documentation_IT) Su Linux, per usare il force feedback degli emulatori nativi (attualmente MAME, Flycast o i loro core RetroArch), prova [QMamehook](https://github.com/SeongGino/QMamehook).

<a id="modifica-dell-id-usb-per-pistole-multiple-italiano"></a>

### Più pistole e multigiocatore
Per giocare con più pistole sullo stesso computer, assegna a ciascuna un numero di giocatore diverso nella WebApp: P1, P2, P3 o P4. Ogni pistola avrà così un Product ID diverso, che permette a programmi come RetroArch e TeknoParrot di distinguerle. Non serve cambiare il Vendor ID.

1. Collega alla WebApp una pistola alla volta e apri **Impostazioni Gun → Identificatore TinyUSB**.
2. Scegli il giocatore con i pulsanti **P1**–**P4**: **P1** per la prima pistola, **P2** per la seconda, e così via. Dopo un'installazione pulita ogni pistola è **P1**. Con **Visualizzazione avanzata** puoi invece inserire un ID prodotto e un nome personalizzati.
3. Salva e riavvia la pistola.

Il numero del giocatore imposta anche i tasti Start e Select (P1: 1 e 5, P2: 2 e 6, P3: 3 e 7, P4: 4 e 8; con un ID personalizzato restano quelli di P1), compare sui display OLED, sui LED del pedale e sul mirino video ed è il numero da usare per la porta COM di MAMEHOOKER (COM1 per P1, COM2 per P2, ecc.).

**Gioco senza fili con più pistole:** possono giocare senza fili fino a quattro pistole, ognuna con **il proprio dongle** e, se vuoi, il proprio pedale wireless; ogni dongle si associa a una sola pistola. Non importa a quale dongle si associ una pistola: il dongle assume l'identità della pistola (nome, numero del giocatore e numero di serie USB), quindi il computer vede sempre P1 come P1. Associazione e canali radio sono automatici: non c'è nulla da impostare.

Se vuoi, prepara una pistola alla volta: inserisci il primo dongle, attendi circa 20 secondi, accendi il primo pedale e poi la prima pistola, quindi fai lo stesso con la successiva. Così ogni dongle sceglie il canale tenendo conto delle interferenze dei dongle e delle pistole già in uso, e ogni pedale si associa alla pistola giusta, perché un pedale si associa alla prima pistola che lo cerca.

---
### Domande o Problemi?
Per supporto tecnico e per unirti alla community, consulta la [sezione Community e Supporto](../../README.md#community-support-italiano) nella Home del progetto.
