<a id="english-version"></a>

<p align="center">
  <a href="#english-version"><img src="docs/img/gb.png" width="20" alt="English"> English Version</a> &nbsp;•&nbsp; <a href="#versione-italiana"><img src="docs/img/it.png" width="20" alt="Italiano"> Versione Italiana</a>
</p>

# OpenFIRE Firmware for ESP32

<p align="center">
  <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/releases"><img src="https://img.shields.io/github/v/release/alessandro-satanassi/OpenFIRE-Firmware-ESP32?include_prereleases&style=flat-square&color=007ec6&label=latest%20version" alt="Latest Version"></a> <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32"><img src="https://img.shields.io/github/languages/top/alessandro-satanassi/OpenFIRE-Firmware-ESP32?style=flat-square&color=success" alt="Top Language"></a> <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32"><img src="https://img.shields.io/badge/Platform-PlatformIO-orange?style=flat-square&logo=platformio" alt="PlatformIO"></a> <a href="#community-support-english"><img src="https://img.shields.io/badge/Discord-Community-5865F2?style=flat-square&logo=discord&logoColor=white" alt="Discord Community"></a> <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/blob/main/LICENSE"><img src="https://img.shields.io/github/license/alessandro-satanassi/OpenFIRE-Firmware-ESP32?style=flat-square" alt="License"></a>
</p>

<p align="center">
  <img src="docs/img/immagine_di_copertina.jpg" alt="OpenFIRE Firmware ESP32 Cover" width="100%">
</p>

<p align="center">
  <b>DOCUMENTATION:</b><br>
  <a href="#getting-started">Getting Started</a> &nbsp; | &nbsp; <a href="lightgun/README.md#english-version">Lightgun Module</a> &nbsp; | &nbsp; <a href="dongle/README.md#english-version">Dongle Receiver</a> &nbsp; | &nbsp; <a href="pedal/README.md#english-version">Wireless Pedal</a> &nbsp; | &nbsp; <a href="scope/README.md#english-version">Video Scope</a> &nbsp; | &nbsp; <a href="scope_dongle/README.md#english-version">Scope Dongle</a>
</p>

<p align="center">
  <a href="https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebFlasher/?lang=en">
    <img src="https://img.shields.io/badge/LAUNCH_WEB_FLASHER-Easiest_way_to_install_firmware_from_browser-2ea44f?style=for-the-badge&logo=googlechrome&logoColor=white" alt="Launch Web Flasher">
  </a><br>
  <a href="https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebApp/?lang=en">
    <img src="https://img.shields.io/badge/OPENFIRE_WEBAPP-Configure_from_your_browser-007ec6?style=for-the-badge" alt="OpenFIRE ESP32 WebApp">
  </a><br>
  <a href="https://alessandro-satanassi.github.io/OpenFIRE-ESP32-Tools/?lang=en">Tools and downloads</a>
</p>

<br>

<p align="center">
  <b>WATCH THE VIDEO SHOWCASE & GAMEPLAY:</b><br><br>
  <a href="https://youtu.be/dccmurhZ-y4"><img src="https://img.youtube.com/vi/dccmurhZ-y4/maxresdefault.jpg" alt="OpenFIRE ESP32 Video Showcase 1" width="260"></a>
  &nbsp;&nbsp;&nbsp;
  <a href="https://youtu.be/D_I9fdZGsl4"><img src="https://img.youtube.com/vi/D_I9fdZGsl4/maxresdefault.jpg" alt="OpenFIRE ESP32 Video Showcase 2" width="260"></a>
  &nbsp;&nbsp;&nbsp;
  <a href="https://youtu.be/Lfmg6ow8PW4"><img src="https://img.youtube.com/vi/Lfmg6ow8PW4/maxresdefault.jpg" alt="OpenFIRE ESP32 Video Showcase 3" width="260"></a>
  <br><br>
  <a href="https://youtu.be/knk8naJV2zQ"><img src="https://img.youtube.com/vi/knk8naJV2zQ/maxresdefault.jpg" alt="OpenFIRE ESP32 Video Showcase 4" width="260"></a>
  &nbsp;&nbsp;&nbsp;
  <a href="https://youtu.be/WzNxs4hhthE"><img src="https://img.youtube.com/vi/WzNxs4hhthE/maxresdefault.jpg" alt="OpenFIRE ESP32 Video Showcase 5" width="260"></a>
  &nbsp;&nbsp;&nbsp;
  <a href="https://youtu.be/iUZgzfO9I_s"><img src="https://img.youtube.com/vi/iUZgzfO9I_s/maxresdefault.jpg" alt="OpenFIRE ESP32 Video Showcase 6" width="260"></a>
  <br><br>
  <a href="https://youtu.be/bdQbaTVNmfU"><img src="https://img.youtube.com/vi/bdQbaTVNmfU/maxresdefault.jpg" alt="OpenFIRE ESP32 Video Showcase 7" width="260"></a>
  &nbsp;&nbsp;&nbsp;
  <a href="https://youtu.be/eRIPmMzM6B4"><img src="https://img.youtube.com/vi/eRIPmMzM6B4/maxresdefault.jpg" alt="OpenFIRE ESP32 Video Showcase 8" width="260"></a>
  &nbsp;&nbsp;&nbsp;
  <a href="https://youtu.be/YSaIMwNO9v8"><img src="https://img.youtube.com/vi/YSaIMwNO9v8/maxresdefault.jpg" alt="OpenFIRE ESP32 Video Showcase 9" width="260"></a>
</p>

---
> **Hardware sponsored by [PCBWay](https://www.pcbway.com)**
---

## At a Glance

OpenFIRE ESP32 turns an ESP32-S3 board into a complete lightgun for modern TVs and monitors, to play with a cable or without.

- **Accurate aiming:** four IR emitters around the screen and a camera in the gun, with tracking refined for the Square layout, even close to the screen and near its edges.
- **Wireless play:** a small USB dongle receives the data from the gun. The computer sees standard mouse, keyboard and gamepad devices, updated 209 times per second exactly as with the USB cable, with no drivers to install. Up to four guns can play together, each with its own dongle.
- **Nothing to install:** the firmware is installed from the browser with the [Web Flasher](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebFlasher/?lang=en), and the gun is configured and tested with the [WebApp](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebApp/?lang=en), online or, without Internet and even from a phone, through the WebApp stored in the gun.
- **Guided calibration:** the WebApp shows at every target whether the camera sees the four emitters well, and refuses the shot when one is missing, so every calibration starts from a good view. When you cannot step back far enough, the tolerant calibration accepts fewer emitters at the edges and corners.
- **One firmware, three cameras:** Wii Cam / DFRobot SEN0158, PixArt PAJ7025R2 and the wide-angle PixArt PAJ7025R3.
- **Complete feedback:** solenoid, rumble motor, NeoPixel LEDs and an OLED display for menus, life and ammo, with game-driven force feedback through MAMEHOOKER and similar programs.
- **Optional wireless pedal** for cover shooters such as the *Time Crisis* series.
- **Optional video scope:** a small round display on the gun shows a magnified view of the game around where you aim, like a real rifle scope. The video comes from the PC without cables, through a **Scope Dongle** and the free **[OpenFIRE Scope Daemon](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon)** program. Up to four scopes, one per player.
- **Compatible with the original OpenFIRE firmware** in everyday use: same features, same outputs to games and same serial commands. It works with emulators such as MAME and RetroArch, with TeknoParrot and with MiSTer FPGA, and it is free and open source like the original project.

To build and set up your first gun, follow [Getting Started](#getting-started).

## Introduction - what is OpenFIRE-firmware *(The Open Four Infra-Red Emitter Light Gun System)*

<details>
<summary>About the original OpenFIRE project</summary>

*... from the [OpenFIRE](https://openfirelightgun.org/) project homepage:*
>OpenFIRE Lightgun is a feature-rich open-source firmware to allow lightgun enthusiasts to build their own lightgun that will work on modern flat screen displays. OpenFIRE uses small infrared LEDs mounted to the perimeter of your display arranged in a rectangle pattern with two on top and two on bottom (dual sensor bar) or a diamond pattern (one at the middle of each side). An infrared detecting camera mounted inside the lightgun is used to track the position of the infrared LEDs to aim your lightgun.
>The OpenFIRE firmware is software that is programmed onto a microcontroller circuit board inside your lightgun. When the trigger is pulled or a button pressed, the firmware sends the appropriate command to your emulator via USB or Bluetooth. The firmware also controls feedbacks such as a solenoid, rumble motor or RGB LEDs to enhance your gaming experience.
>The [OpenFIRE App/GUI](https://github.com/TeamOpenFIRE/OpenFIRE-App) is software that runs on your Windows or Linux computer and is used to configure and test your OpenFIRE lightgun.

</details>

## What is the OpenFIRE-firmware port for ESP32

This repository is a port of the [OpenFIRE firmware](https://github.com/TeamOpenFIRE/OpenFIRE-Firmware) by TeamOpenFIRE to the **ESP32-S3** microcontroller. It keeps the original project's features, with these main differences:

- **Wireless play through a dongle:** instead of Bluetooth, the gun talks to a small dongle plugged into the computer over **ESP-NOW**, the ESP32's own radio protocol. The gun keeps the same responsiveness and behaviour as when it is connected by cable.
- **Refined tracking for the Square and Diamond layouts:** less jitter, better handling of a tilted gun and more tolerance when an emitter briefly disappears from view, for a steadier pointer, accurate up to the screen edges and over a wider range of distances.
- **Configuration in the browser:** the gun is configured with the **[WebApp](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebApp/?lang=en)** instead of the original App.
- **Video scope:** an optional round display mounted on the gun as a sight, which shows the game magnified around the aim point ([scope guide](scope/README.md#english-version)). A ready-to-print enclosure is available: [OpenFIRE-Scope-3D](https://github.com/alessandro-satanassi/OpenFIRE-Scope-3D#-english).

<a id="getting-started"></a>

## Getting Started

New to OpenFIRE? Here is what you need and the steps to follow; each step links to the detailed instructions.

**What you need:** a lightgun built around an ESP32-S3 board, with an IR camera, four IR emitters and buttons. To play without cables you also need a [dongle](dongle/README.md#english-version) plugged into the computer and a battery in the gun; the [wireless pedal](pedal/README.md#english-version) and the [video scope](scope/README.md#english-version) are optional.

**How much work is it?** You can follow the complete [PICON-AS project](https://alessandro-satanassi.github.io/OpenFIRE-PICON-AS-ESP32/) (currently in Italian), with a 3D-printable shell, wiring diagrams and a rechargeable battery, or build your own gun around an ESP32-S3 development board: basic soldering and wiring skills are enough. For the dongle, a ready-made USB stick such as the LILYGO T-Dongle-S3 only needs the firmware, with no soldering ([dongle guide](dongle/README.md#english-version)).

**Two web tools, two jobs:** the Web Flasher installs or updates the firmware on each device, while the WebApp configures and tests the lightgun. Use the Web Flasher first, then the WebApp; both are also linked from the [project hub](https://alessandro-satanassi.github.io/OpenFIRE-ESP32/?lang=en).

1. **Build the lightgun:** an ESP32-S3 board, an IR camera, a trigger and, ideally, the A and B buttons ([hardware requirements](lightgun/README.md#english-version)). Components and purchase links are on the [PICON-AS site](https://alessandro-satanassi.github.io/OpenFIRE-PICON-AS-ESP32/). Note the exact [board variant](lightgun/README.md#board-variant), for example N16R8.
2. **Install the firmware** with the [Web Flasher](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebFlasher/?lang=en) in Chrome, Edge or Opera: choose the device, the board and its variant. For a new board, or to start again from the default settings, choose **Clean Install**: it erases all settings and calibrations.
3. **Open the [WebApp](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebApp/?lang=en)** and connect the lightgun with a USB data cable ([how to connect](lightgun/src/README.md#configuration-with-the-webapp)).
4. **Set pins and camera:** assign the buttons and the camera pins in **Board Layout**, select your camera in **Gun Settings → CAMERA Model** (after a clean installation it is DFRobot/Wii) and, if fitted, enable the OLED display; then save ([details](lightgun/src/README.md#camera-display-and-startup-settings)).
5. **Mount the four IR emitters** around the screen ([IR emitter setup](lightgun/src/README.md#ir-emitter-setup)).
6. **Calibrate** each profile you use, then save ([how to calibrate](lightgun/src/README.md#how-to-calibrate)).
7. **Test** the buttons in **Gun Tests**, the camera with **Open IR Camera Tester...** and the aim with **Open Aim Test...** ([test mode](lightgun/src/README.md#test-mode)).
8. **Play** with the USB cable, or wirelessly: plug in the [dongle](dongle/README.md#english-version) and wait about 20 seconds, switch on the [wireless pedal](pedal/README.md#english-version) if you use one, then switch on the gun. [Your First Game](lightgun/src/README.md#your-first-game) explains how to leave configuration and set up the game's inputs. For two to four players, see [several guns](lightgun/src/README.md#multiple-guns-and-multiplayer).
9. **Add the video scope (optional):** build the [Scope](scope/README.md#english-version) and connect it to the gun, plug a [Scope Dongle](scope_dongle/README.md#english-version) into the computer, then download and run the **OpenFIRE Scope Daemon** from **[https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest)**. Switch on the gun: the scope pairs by itself and shows the game around your aim. On Windows, to see a game that does not send its video to the daemon, tick **Screen capture on** in the menu of the daemon's icon, or let the capture start by itself in **Settings > Screen capture**; until then the scope shows `NO SIGNAL`. On Linux and macOS the scope shows only games that send their video to the daemon. What to do the first time and every time you play, step by step: [Quick Start of the scope](scope/README.md#quick-start).

For a first test after calibration, try [OpenFIRE ShootingGallery](https://alessandro-satanassi.itch.io/openfire-shootinggallery), a mini-game created for testing your lightgun, playable online or available to download for Windows, Linux and macOS.

If something does not work, see [Common Problems](lightgun/src/README.md#common-problems). The [operational manual](lightgun/src/README.md#english-version) explains buttons, pause mode and profiles.

## Try the Video Scope

| [<img src="docs/img/sniper_protocol_en.jpg" width="420" alt="OpenFIRE – Sniper Protocol, title screen">](https://github.com/alessandro-satanassi/OpenFIRE-SniperProtocol#english) | [<img src="docs/img/scope_3d.jpg" width="420" alt="Photo of the 3D-printed OpenFIRE scope">](https://github.com/alessandro-satanassi/OpenFIRE-Scope-3D#-english) |
| :---: | :---: |
| **Play: OpenFIRE – Sniper Protocol** | **Build: OpenFIRE-Scope-3D** |
| A free arcade shooter made to enjoy the video scope to the full. Find the right window on the screen, then look through the scope to tell the attacker from the hostage. | The body of the scope, ready to print in 3D. It goes together without glue and clamps onto a Picatinny rail. A step-by-step guide takes you from the printer to the finished scope. |
| **[Download the game](https://github.com/alessandro-satanassi/OpenFIRE-SniperProtocol/releases/latest)** · [Discover the game](https://github.com/alessandro-satanassi/OpenFIRE-SniperProtocol#english) | **[Print and build the scope](https://github.com/alessandro-satanassi/OpenFIRE-Scope-3D#-english)** · [Wiring and firmware](scope/README.md#english-version) |

**No scope yet? You can play right now.** The game also works with the gun alone, or with just a mouse: the scope then appears on the monitor. It is for Windows, Linux and macOS. With an OpenFIRE gun, recoil, rumble, LEDs and the ammo display follow the game without installing MAMEHOOKER. To play with the scope on the gun, see the [three steps](scope/README.md#try-it-with-sniper-protocol).

## Main Features and Capabilities
The firmware turns the microcontroller into a complete lightgun controller, with the features of the original project:

* **Advanced IR tracking:** four infrared points with real-time perspective correction, so aiming stays accurate even when you do not stand exactly in front of the screen. Double lightbar (Square, recommended) and Diamond layouts are supported.
* **Complete peripheral support:** recoil and vibration (solenoid and rumble motor), solenoid temperature monitoring with a TMP36 sensor, and NeoPixel WS2812B or RGB lighting.
* **Flexible inputs and mapping:** keyboard, 5-button absolute-positioning mouse and dual-stick gamepad with D-pad, all at the same time, with every button freely remappable.
* **WebApp and internal memory:** configure and test the lightgun with the online or built-in **[OpenFIRE ESP32 WebApp](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebApp/?lang=en)**. Calibration profiles and settings are stored in the gun; save before disconnecting or switching it off.
* **OLED display:** an SSD1306 I2C display for the pause menu, the calibration guide, the connection status and the life and ammo counters.
* **Broad compatibility:** works with PC force feedback programs (such as MAMEHOOKER, The Hook Of The Reaper and QMamehook) and with MiSTer FPGA.

On top of these, the ESP32 port offers:

<p align="center">
  <img src="lightgun/docs/img/webapp_board_layout.png" alt="OpenFIRE ESP32 WebApp, Board Layout tab" width="80%">
</p>

* **Configuration in the browser:** the **[OpenFIRE ESP32 WebApp](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebApp/?lang=en)** maps pins and buttons, chooses the camera, calibrates the profiles and tests the lightgun, with nothing to install. Use it online through the USB cable or the paired dongle, or hold **B while switching on for about 2 seconds** to start the WebApp stored in the gun, reachable over Wi-Fi or USB networking, phones included.
* **Firmware update without opening the gun:** hold **Trigger + A while switching on for about 2 seconds**, then connect the gun's USB OTG port to the computer and use the Web Flasher. Normal updates keep settings and calibrations; a clean installation erases them. Use lightgun, dongle, pedal, scope and scope dongle firmware from the same release.
* **Three camera models in one firmware:** DFRobot SEN0158 / Wii Cam, PixArt PAJ7025R2 and the wide-angle PAJ7025R3, chosen in the WebApp. The firmware corrects the distortion of the wide-angle lens, and **Gun Settings → CAMERA Model → Refine lens...** measures the lens of your own camera by sweeping the gun over the screen (do it before calibrating).
* **Calibration with the four corners:** ten targets, including the corners of the screen, so the aim stays on target across the whole screen. In the WebApp the crosshair is green when the camera sees all four emitters well, orange when one is weak and red when one is missing, and a shot is refused while an emitter is not seen or the gun is rotated too much. From the gun, the cursor traces a small circle on each target and the OLED display shows where the target is.
* **Tolerant calibration:** when you cannot step back far enough, the **Tolerant calibration** option accepts fewer emitters at the edges and corners ([how it works](lightgun/src/README.md#tolerant-calibration)). The standard calibration stays the default and the most precise.
* **Emitter placement:** besides the recommended vertical rectangle, the Square layout also works with the LEDs at the screen corners. The alignment assistant places the LEDs for the best precision at your playing distance, and the IR camera test shows the size and brightness of each light spot.
* **Parallax correction:** for guns with the camera below the sight, the aim stays on target when you play closer to or farther from the screen than where you calibrated.
* **Tests:** **Open Aim Test...** checks aim, buttons and recoil together on a fullscreen grid, and **Measure Polling Rate** shows how often the gun sends its aim to the computer, by cable or through the dongle (about 209 times per second).
* **Wireless power saving:** on battery the gun goes into standby after 15 minutes without use (or 5, 30, 60 minutes, or never), and the scope goes to sleep with it; pull the trigger to resume, still paired. The pedal switches off its radio after 15 minutes without presses and wakes up with a press.
* **Wireless transmit power:** from 2 to 20 dBm, in **Gun Settings → Input / Output** (shown with **View > Show Unsafe Settings**).
* **Output mode from the pause menu:** switch between absolute mouse and gamepad (aim on the right or the left stick) while you play, from the Simple Pause Menu or with Select + Up / Select + Down in Hotkey pause mode.
* **Normally closed (NC) inputs:** buttons, pedals and switches with a normally closed contact, such as the Blamcon Vyper loader, work by ticking **NC** next to their pin in **Board Layout**.
* **Video scope:** a round display on the gun shows the game magnified around the aim, up to 60 frames per second, with the image kept upright when you tilt the gun ([scope guide](scope/README.md#english-version)).

[Open the ecosystem hub](https://alessandro-satanassi.github.io/OpenFIRE-ESP32/?lang=en) for configuration, firmware installation and downloads.

## Project Philosophy and Porting

<details>
<summary>Background and development of the ESP32 port</summary>

This port brings a complete open-source lightgun to a board that can also work without cables. It is built with PlatformIO and, apart from the wireless part, stays very close to the original TeamOpenFIRE code:

* **Transparent wireless:** the gun and its dongle talk directly over ESP-NOW, and the computer sees a standard USB device, with no perceptible latency and no extra drivers or software.
* **Refined tracking:** the Square and Diamond layout calculations were reworked for a very steady pointer even close to the screen and with the gun tilted on its axis. When these improvements have proven themselves, I intend to offer them to the original project through a Pull Request, so the whole OpenFIRE community can benefit.
* **Faithful to the original:** apart from the ESP32 adaptations and the radio link, the control logic follows the official version, so improvements and fixes from TeamOpenFIRE can keep flowing into this port.

Special thanks to TeamOpenFIRE for their excellent work on the original firmware: the core architecture is theirs, and so is our gratitude for making such an advanced system available to everyone.

</details>

## Supported Microcontrollers
The project is built and tested for the **ESP32-S3**, which supports every feature, including the ESP-NOW wireless link and the USB OTG port that presents the gun to the computer *(for example ESP32-S3-WROOM1-DevKitC-1, Waveshare ESP32-S3-PICO, Waveshare ESP32-S3-ZERO, LILYGO T-Dongle-S3, ESP32-S3 Pocket Dongle S3)*. The video scope and its Scope Dongle use the **ESP32-C5**, for its 5 GHz Wi-Fi 6 radio *(Waveshare ESP32-C5-ZERO, LILYGO T-Dongle-C5)*.

For the easiest build, these boards are recommended:

| Device | Recommended Boards | Usage |
| :--- | :---: | :--- |
| **Lightgun** | <img src="docs/board_scheme/ESP32S3-Devkit-C.svg" width="44%"> <img src="docs/board_scheme/esp32-s3-pico.svg" width="40%"> | **ESP32-S3-DevKitC-1 / Waveshare S3-PICO**<br>Ideal inside the gun shell, with plenty of pins for all the buttons, the camera and the feedback devices. |
| **Dongle** | <img src="docs/board_scheme/LILYGO-T-Dongle-S3-ESP32-S3.svg" width="45%"> <img src="docs/board_scheme/esp32-s3-pocket-dongle-s3.svg" width="45%"> | **LILYGO T-Dongle-S3 / Pocket Dongle S3**<br>Ready-made sticks with a built-in USB connector: plug them straight into the computer, no cables or soldering. |
| **Pedal** | <img src="docs/board_scheme/esp32-s3-zero.svg" width="45%"> | **Waveshare ESP32-S3-ZERO**<br>Tiny, so it fits inside a pedal, where space is tight and only a few pins are needed. |
| **Scope** | <img src="docs/board_scheme/esp32-c5-zero.svg" width="45%"> | **Waveshare ESP32-C5-ZERO**<br>Tiny, so it fits on the gun behind the round display of the scope. |
| **Scope Dongle** | <img src="docs/board_scheme/LILYGO-T-Dongle-C5.svg" width="45%"> <img src="docs/board_scheme/esp32-c5-zero.svg" width="40%"> | **LILYGO T-Dongle-C5 / Waveshare ESP32-C5-ZERO**<br>The LILYGO stick plugs straight into the computer with its own display; the Waveshare board connects with a USB-C cable. |

**Any standard ESP32-S3 board, any role:** apart from the USB sticks (LILYGO T-Dongle-S3, Pocket Dongle S3), which are made to be plugged into the computer as receivers, an ESP32-S3 DevKitC-1, S3-PICO or S3-ZERO can be used for the lightgun, the pedal or even a home-made dongle with a USB cable. The Scope and the Scope Dongle need an ESP32-C5 board instead (Waveshare ESP32-C5-ZERO, or the LILYGO T-Dongle-C5 for the Scope Dongle). Each module's guide shows the wiring.

> *RP2040 boards: the code still builds for the original RP2040 boards, but only for wired USB play. Development and all the wireless features are focused on the ESP32-S3.*

## System Architecture
The project has five parts, each with its own guide:

<p align="center">
  <img src="docs/img/architecture_en.png" alt="System architecture: the wireless pedal (optional) connects to the lightgun via ESP-NOW, the lightgun connects via ESP-NOW to the dongle, which is plugged into the PC by USB; for wired play the lightgun is connected to the PC directly by USB cable; the video scope (optional) is wired to the lightgun and receives the video over 5 GHz Wi-Fi from the Scope Dongle, plugged into the PC by USB, where the Scope Daemon runs" width="100%">
</p>

For wireless play the pedal talks to the lightgun, and the lightgun to the dongle plugged into the PC. For wired play the lightgun is connected to the PC directly by USB cable. The video scope works the same way with both: it has its own Scope Dongle and its own radio link.

1. ***Lightgun Firmware***
   The heart of the system: camera, buttons and feedback devices (solenoid, rumble, LEDs), wired or wireless.
   Guide: **[Lightgun Folder](lightgun/README.md#english-version)**

2. ***Receiver Dongle***
   The invisible bridge between the lightgun and the PC: it receives the gun's data over ESP-NOW and presents it to the computer as standard USB devices.
   Guide: **[Dongle Folder](dongle/README.md#english-version)**

3. ***Wireless Pedal***
   Optional, but essential for cover shooters such as Time Crisis. It talks directly to the gun with very low latency, with no cable across the floor.
   Guide: **[Pedal Folder](pedal/README.md#english-version)**

4. ***Video Scope***
   Optional: a round display on the gun that shows the game magnified around the aim, connected to the gun with four wires (power and data).
   Guide: **[Scope Folder](scope/README.md#english-version)**

5. ***Scope Dongle and OpenFIRE Scope Daemon***
   The Scope Dongle, plugged into the computer, sends the video to the scope over 5 GHz Wi-Fi. The video comes from the **[OpenFIRE Scope Daemon](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon)**, a free program that runs on the PC (Windows, Linux and macOS): it takes the image around the aim point from the screen (on Windows) or receives it from games that support the scope.
   Guide: **[Scope Dongle Folder](scope_dongle/README.md#english-version)** · Download: **[https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest)**

## Quick Installation (Web Flasher)

The recommended way to install or update the firmware of any module (Lightgun, Dongle, Pedal, Scope or Scope Dongle) is the Web Flasher. No drivers and no programs: everything runs in your browser.

* **Requirements:** a computer with Google Chrome, Microsoft Edge or Opera.

**[LAUNCH OPENFIRE ESP32 WEB FLASHER](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebFlasher/?lang=en)**

> **For advanced users:** if your browser does not support the Web Flasher, or you prefer the command line, each module's guide explains how to install the `.bin` files yourself.

## Connectivity Management
The gun chooses the connection by itself:

* **USB cable:** if the gun is connected to the computer by a USB data cable when you switch it on, it plays wired and switches the radio off.
* **Wireless:** without the cable, the gun looks for its dongle and pairs with it automatically; the dongle has already chosen the radio channel with the least interference. If **Wireless pedal** is enabled, the gun then looks for the pedal for 10 seconds. From then on the computer sees the gun exactly as if it were connected by cable.
* **Fast reconnection:** if you switch only the gun off and on again, it reconnects almost instantly to the dongle and pedal it was paired with, as long as they stayed on. After restarting the dongle, restart the wireless pedal too, if used, and then the gun: the dongle may have selected a different radio channel. If you restart only the pedal, restart the gun too.
* **Status at a glance:** the gun and dongle displays show icons for the connection type and status; the pedal uses its 4 LEDs.
* **Video scope:** the scope gets its player number from the gun and pairs by itself with a free Scope Dongle on a 5 GHz channel, separate from the gun's link. It stays paired with it until both are restarted ([scope guide](scope/README.md#english-version)).

The [lightgun guide](lightgun/README.md#english-version) describes the startup sequence step by step.

## PICON-AS Hardware Project
To build a fully wireless, battery-powered lightgun for this firmware, there is the **PICON-AS** reference project: a lightgun derived from PICON-OG, designed around a rechargeable 21700 Li-ion battery and the wireless ecosystem. It includes detailed assembly instructions, STL files for 3D printing and wiring diagrams.

Hardware manual: **[PICON-AS Documentation Site](https://alessandro-satanassi.github.io/OpenFIRE-PICON-AS-ESP32/)**

> [!NOTE]
> The site is already usable and its technical content is correct; a few instruction sections are still being written. It is currently in Italian only and will be translated into English once complete.

## Further Reading

- [Operational manual](lightgun/src/README.md#english-version): buttons, pause mode, calibration, profiles, common problems and known limitations.
- [MAMEHOOKER documentation](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/wiki/MAMEHOOKER_Documentation_EN): setting up game-driven force feedback.
- [OpenFIRE serial commands](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/wiki/Serial_Commands_OpenFIRE_EN): the commands the gun accepts from force-feedback programs.
- [Video scope](scope/README.md#english-version) and [Scope Dongle](scope_dongle/README.md#english-version): building, installing and using the scope.
- [OpenFIRE Scope Daemon](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon): the PC program that sends the video to the scopes; for game developers, it also explains how to send the video from a game.
- [Build guide](lightgun/docs/COMPILING.md): for developers who want to build the firmware themselves.

<a id="community-support-english"></a>

## Community and Support

Depending on the kind of help you need, you can join two Discord communities:

* **Official OpenFIRE Server:** the main place for the firmware. For questions about the software, technical issues or news, this is the right place. **Visit the `#software-ports` channel**, dedicated to ports like this ESP32 one.
<br><a href="https://discord.gg/G8XMdCR5pf"><img src="https://img.shields.io/badge/Discord-OpenFIRE%20Official-5865F2?style=for-the-badge&logo=discord&logoColor=white" alt="OpenFIRE Discord"></a>

* **DIY Lightgun Builders:** the place for advice on building the hardware, 3D printing and soldering, or to show off your finished PICON-AS (there is a dedicated **`#Picon-AS`** channel).
<br><a href="https://discord.gg/8fm4YUxEsa"><img src="https://img.shields.io/badge/Discord-Hardware%20&%20Builds-5865F2?style=for-the-badge&logo=discord&logoColor=white" alt="Builders Discord"></a>

**Useful websites:**
* [OpenFIRE ESP32 Hub](https://alessandro-satanassi.github.io/OpenFIRE-ESP32/?lang=en)
* [OpenFIRE ESP32 WebApp (configuration)](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebApp/?lang=en)
* [OpenFIRE Firmware (Official Site)](https://openfirelightgun.org/)
* [OpenFIRE ESP32 Tools (desktop App and other downloads)](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-Tools/?lang=en)
* [DIY Lightgun](https://diylightgun.com/lightguns/?pt=lightgun)
* [Picon-AS (Picon-AS lightgun website)](https://alessandro-satanassi.github.io/OpenFIRE-PICON-AS-ESP32/)

**Related GitHub repositories:**
* [OpenFIRE Firmware ESP32 (this repository)](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32)
* [OpenFIRE Scope Daemon (the PC program for the video scope)](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon)
* [OpenFIRE Firmware (original, RP2040)](https://github.com/TeamOpenFIRE/OpenFIRE-Firmware)
* [OpenFIRE App (original project, not the ESP32 configuration App)](https://github.com/TeamOpenFIRE/OpenFIRE-App)
* [OpenFIRE Boards (for developers adding a new board to the project)](https://github.com/TeamOpenFIRE/OpenFIRE-Boards)

## Sponsorship & Support

A special thanks to **[PCBWay](https://www.pcbway.com)** for sponsoring the hardware development of this project. Their professional PCB manufacturing has been fundamental in turning our schematics into reliable, high-quality boards.

We chose PCBWay for their:
* **Manufacturing precision:** excellent solder mask and silkscreen quality, even on dense designs.
* **Reliability:** consistent quality across different batches.
* **Fast prototyping:** short turnaround times that sped up our testing considerably.

<p align="left">
  <a href="https://www.pcbway.com">
    <img src="lightgun/docs/img/pcbway-logo.png" alt="PCBWay - PCB Prototype & Fabrication" width="200">
  </a>
</p>

## Credits & Acknowledgments

### Original OpenFIRE Core Team & Contributors
A special thanks to the original authors and the OpenFIRE community, without whom this port and its additions (dongle, pedal and video scope) would never have existed:
* **That One Seong** (`SeongsSeongs@gmail.com`): lead developer and coordinator of the OpenFIRE project.
* **Samuel Ballantyne (Samco)** (`samuelballantyne@hotmail.com`): for his original SAMCO project, the gorgeous OpenFIRE branding and the perspective-based tracking system.
* **Mike Lynch (Prow7)**: for his enhanced SAMCO fork, the basis of pause mode and of the saving system.
* **Odwalla-J, mrkylegp, RG2020 & lemmingDev**: for prerelease consultation, bug testing and feedback.
* **The IR-GUN4ALL testers**: for their early feedback and feature requests. This wouldn't have happened without you lot!
* **Chris Young**: for his TinyUSB compatible library (now part of `TinyUSB_Devices`).

### ESP32 Port Contributors
A huge thank you to those who personally supported the development and testing of this ESP32 port:
* **Reverse Cosmos**: for his invaluable help and the time spent testing the OpenFIRE ESP32 firmware.
* **VINNY!**: for designing the mechanical parts and providing the .stl files of the wireless pedal.
* **Alextrical**: for designing the PCBs for the PixArt PAJ7025R2 and PixArt PAJ7025R3 cameras.

## License, Commercial Use, and Forks

The official firmware downloads are **free of charge**; you do not need to buy a licence to use them. Distribution and modification are governed by the [GNU LGPL licence included in the repository](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/blob/main/LICENSE). In addition, we ask those who build on this work to respect the following:

* **No rebranding:** forks made only to rebrand the project (changing names and logos to present it as one's own) are strongly **DISCOURAGED**. We ask forks to keep the OpenFIRE name and credit both the original core authors (That One Seong, Samco, Prow7) and the author of this ESP32 wireless port (Alessandro Satanassi).

* **Commercial integrations:** we ask makers of products using this firmware (for example pre-assembled lightguns for sale) to state it clearly and credit both the core authors and the port author. Anyone profiting from this volunteer work is also invited to consider a donation or sponsorship.
  * For commercial enquiries, collaborations or licensing about this **ESP32 port and the wireless ecosystem (dongle, pedal and video scope)**, contact *Alessandro Satanassi* (`alessandro@cittini.it`).
  * For commercial or licensing enquiries about the **original OpenFIRE core**, open a thread in the Discussions section of the [original repository](https://github.com/TeamOpenFIRE/OpenFIRE-Firmware) or contact *That One Seong* (`SeongsSeongs@gmail.com`) and/or *Samuel Ballantyne* (`samuelballantyne@hotmail.com`).

* **GNU LGPL compliance:** anyone redistributing the firmware, whether unchanged or modified, must comply with its licence, including the requirements concerning copyright notices and access to the corresponding source code. Refer to `LICENSE` for the full conditions.

* **Official downloads:** download the firmware from this project's Releases page or Web Flasher. Paid hardware, assembly or support services are separate from the official firmware, which is available free of charge.

---

<a id="versione-italiana"></a>

<p align="center">
  <a href="#english-version"><img src="docs/img/gb.png" width="20" alt="English"> English Version</a> &nbsp;•&nbsp; <a href="#versione-italiana"><img src="docs/img/it.png" width="20" alt="Italiano"> Versione Italiana</a>
</p>

# OpenFIRE Firmware per ESP32

<p align="center">
  <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/releases"><img src="https://img.shields.io/github/v/release/alessandro-satanassi/OpenFIRE-Firmware-ESP32?include_prereleases&style=flat-square&color=007ec6&label=ultima%20versione" alt="Ultima Versione"></a> <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32"><img src="https://img.shields.io/github/languages/top/alessandro-satanassi/OpenFIRE-Firmware-ESP32?style=flat-square&color=success" alt="Linguaggio Principale"></a> <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32"><img src="https://img.shields.io/badge/Platform-PlatformIO-orange?style=flat-square&logo=platformio" alt="PlatformIO"></a> <a href="#community-support-italiano"><img src="https://img.shields.io/badge/Discord-Community-5865F2?style=flat-square&logo=discord&logoColor=white" alt="Discord Community"></a> <a href="https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/blob/main/LICENSE"><img src="https://img.shields.io/github/license/alessandro-satanassi/OpenFIRE-Firmware-ESP32?style=flat-square&label=licenza" alt="Licenza"></a>
</p>

<p align="center">
  <img src="docs/img/immagine_di_copertina.jpg" alt="OpenFIRE Firmware ESP32 Cover" width="100%">
</p>

<p align="center">
  <b>DOCUMENTAZIONE:</b><br>
  <a href="#primi-passi">Primi passi</a> &nbsp; | &nbsp; <a href="lightgun/README.md#versione-italiana">Modulo Lightgun</a> &nbsp; | &nbsp; <a href="dongle/README.md#versione-italiana">Ricevitore Dongle</a> &nbsp; | &nbsp; <a href="pedal/README.md#versione-italiana">Pedale Wireless</a> &nbsp; | &nbsp; <a href="scope/README.md#versione-italiana">Mirino Video</a> &nbsp; | &nbsp; <a href="scope_dongle/README.md#versione-italiana">Scope Dongle</a>
</p>

<p align="center">
  <a href="https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebFlasher/?lang=it">
    <img src="https://img.shields.io/badge/AVVIA_WEB_FLASHER-Installazione_semplice_del_firmware_dal_browser-2ea44f?style=for-the-badge&logo=googlechrome&logoColor=white" alt="Avvia Web Flasher">
  </a><br>
  <a href="https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebApp/?lang=it">
    <img src="https://img.shields.io/badge/OPENFIRE_WEBAPP-Configura_dal_browser-007ec6?style=for-the-badge" alt="OpenFIRE ESP32 WebApp">
  </a><br>
  <a href="https://alessandro-satanassi.github.io/OpenFIRE-ESP32-Tools/?lang=it">Tools e download</a>
</p>

<br>

<p align="center">
  <b>GUARDA I VIDEO SHOWCASE & GAMEPLAY:</b><br><br>
  <a href="https://youtu.be/dccmurhZ-y4"><img src="https://img.youtube.com/vi/dccmurhZ-y4/maxresdefault.jpg" alt="OpenFIRE ESP32 Video Showcase 1" width="260"></a>
  &nbsp;&nbsp;&nbsp;
  <a href="https://youtu.be/D_I9fdZGsl4"><img src="https://img.youtube.com/vi/D_I9fdZGsl4/maxresdefault.jpg" alt="OpenFIRE ESP32 Video Showcase 2" width="260"></a>
  &nbsp;&nbsp;&nbsp;
  <a href="https://youtu.be/Lfmg6ow8PW4"><img src="https://img.youtube.com/vi/Lfmg6ow8PW4/maxresdefault.jpg" alt="OpenFIRE ESP32 Video Showcase 3" width="260"></a>
  <br><br>
  <a href="https://youtu.be/knk8naJV2zQ"><img src="https://img.youtube.com/vi/knk8naJV2zQ/maxresdefault.jpg" alt="OpenFIRE ESP32 Video Showcase 4" width="260"></a>
  &nbsp;&nbsp;&nbsp;
  <a href="https://youtu.be/WzNxs4hhthE"><img src="https://img.youtube.com/vi/WzNxs4hhthE/maxresdefault.jpg" alt="OpenFIRE ESP32 Video Showcase 5" width="260"></a>
  &nbsp;&nbsp;&nbsp;
  <a href="https://youtu.be/iUZgzfO9I_s"><img src="https://img.youtube.com/vi/iUZgzfO9I_s/maxresdefault.jpg" alt="OpenFIRE ESP32 Video Showcase 6" width="260"></a>
  <br><br>
  <a href="https://youtu.be/SfQCSuYQOSA"><img src="https://img.youtube.com/vi/SfQCSuYQOSA/maxresdefault.jpg" alt="OpenFIRE ESP32 Video Showcase 7" width="260"></a>
  &nbsp;&nbsp;&nbsp;
  <a href="https://youtu.be/jKPUAKSfPyU"><img src="https://img.youtube.com/vi/jKPUAKSfPyU/maxresdefault.jpg" alt="OpenFIRE ESP32 Video Showcase 8" width="260"></a>
  &nbsp;&nbsp;&nbsp;
  <a href="https://youtu.be/YSaIMwNO9v8"><img src="https://img.youtube.com/vi/YSaIMwNO9v8/maxresdefault.jpg" alt="OpenFIRE ESP32 Video Showcase 9" width="260"></a>
</p>

---
> **Hardware sponsored by [PCBWay](https://www.pcbway.com)**
---

## In breve

OpenFIRE ESP32 trasforma una scheda ESP32-S3 in una lightgun completa per TV e monitor moderni, da usare via cavo o senza fili.

- **Mira precisa:** quattro emettitori IR intorno allo schermo e una telecamera nella pistola, con un tracciamento affinato per il layout Square, anche vicino allo schermo e ai suoi bordi.
- **Gioco senza fili:** un piccolo dongle USB riceve i dati dalla pistola. Il computer vede normali dispositivi mouse, tastiera e gamepad, aggiornati 209 volte al secondo esattamente come con il cavo USB, senza driver da installare. Fino a quattro pistole possono giocare insieme, ognuna con il proprio dongle.
- **Niente da installare:** il firmware si installa dal browser con il [Web Flasher](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebFlasher/?lang=it) e la pistola si configura e si prova con la [WebApp](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebApp/?lang=it), online oppure, senza Internet e anche da telefono, con la WebApp contenuta nella pistola.
- **Calibrazione guidata:** la WebApp mostra a ogni bersaglio se la telecamera vede bene i quattro emettitori e rifiuta il tiro quando ne manca uno, così ogni calibrazione parte da una buona visuale. Quando non puoi allontanarti abbastanza, la calibrazione tollerante accetta meno emettitori ai bordi e agli angoli.
- **Un firmware, tre telecamere:** Wii Cam / DFRobot SEN0158, PixArt PAJ7025R2 e PixArt PAJ7025R3 grandangolare.
- **Feedback completo:** solenoide, motore rumble, LED NeoPixel e display OLED per menu, vite e munizioni, con force feedback guidato dal gioco tramite MAMEHOOKER e programmi simili.
- **Pedale wireless facoltativo** per i cover shooter come la serie *Time Crisis*.
- **Mirino video facoltativo:** un piccolo display rotondo sulla pistola mostra il gioco ingrandito intorno al punto in cui miri, come un vero cannocchiale da fucile. Il video arriva dal PC senza fili, tramite uno **Scope Dongle** e il programma gratuito **[OpenFIRE Scope Daemon](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon#versione-italiana)**. Fino a quattro mirini, uno per giocatore.
- **Compatibile con il firmware OpenFIRE originale** nell'uso di tutti i giorni: stesse funzioni, stesse uscite verso i giochi e stessi comandi seriali. Funziona con emulatori come MAME e RetroArch, con TeknoParrot e con MiSTer FPGA, ed è libero e gratuito come il progetto originale.

Per costruire e configurare la tua prima pistola segui i [Primi passi](#primi-passi).

## Premessa - cos'è OpenFIRE-firmware *(The Open Four Infra-Red Emitter Light Gun System)*

<details>
<summary>Il progetto OpenFIRE originale</summary>

*... dalla homepage del progetto [OpenFIRE](https://openfirelightgun.org/):*
>OpenFIRE Lightgun è un firmware open source ricco di funzionalità che consente agli appassionati di costruire la propria lightgun compatibile con i moderni schermi piatti. OpenFIRE utilizza piccoli LED a infrarossi montati sul perimetro del display, disposti secondo uno schema rettangolare con due in alto e due in basso (configurazione a doppia barra sensore) oppure a diamante (uno al centro di ogni lato). Una telecamera a infrarossi montata all'interno della lightgun viene utilizzata per tracciare la posizione dei LED e consentire il puntamento.
>Il firmware OpenFIRE è il software che viene programmato sulla scheda del microcontrollore all'interno della lightgun. Quando viene premuto il grilletto o un pulsante, il firmware invia il comando appropriato all'emulatore tramite USB o Bluetooth. Il firmware gestisce inoltre i sistemi di feedback, come solenoidi, motori rumble o LED RGB, per arricchire l'esperienza di gioco.
>L'[App/GUI OpenFIRE](https://github.com/TeamOpenFIRE/OpenFIRE-App) è il software applicativo, compatibile con sistemi Windows o Linux, utilizzato per configurare e testare la tua lightgun OpenFIRE.

</details>

## Cos'è il porting di OpenFIRE-firmware per ESP32

Questo repository è il porting del [firmware OpenFIRE](https://github.com/TeamOpenFIRE/OpenFIRE-Firmware) del TeamOpenFIRE sul microcontrollore **ESP32-S3**. Mantiene le funzionalità del progetto originale, con queste differenze principali:

- **Gioco senza fili tramite un dongle:** invece del Bluetooth, la pistola comunica con un piccolo dongle inserito nel computer tramite **ESP-NOW**, il protocollo radio dell'ESP32. La pistola mantiene la stessa reattività e lo stesso comportamento di quando è collegata via cavo.
- **Tracciamento affinato per i layout Square e Diamond:** meno tremolio, migliore gestione della pistola inclinata e più tolleranza quando un emettitore sparisce per un attimo dalla vista, per un puntatore più stabile, preciso fino ai bordi dello schermo e su una gamma di distanze più ampia.
- **Configurazione nel browser:** la pistola si configura con la **[WebApp](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebApp/?lang=it)** invece che con l'App originale.
- **Mirino video:** un display rotondo facoltativo montato sulla pistola come mirino, che mostra il gioco ingrandito intorno al punto di mira ([guida dello scope](scope/README.md#versione-italiana)). È disponibile una custodia pronta da stampare: [OpenFIRE-Scope-3D](https://github.com/alessandro-satanassi/OpenFIRE-Scope-3D#-italiano).

<a id="primi-passi"></a>

## Primi passi

Non conosci ancora OpenFIRE? Ecco cosa ti serve e i passi da seguire; ogni passo rimanda alle istruzioni dettagliate.

**Cosa ti serve:** una lightgun basata su una scheda ESP32-S3, con una telecamera IR, quattro emettitori IR e i pulsanti. Per giocare senza fili servono anche un [dongle](dongle/README.md#versione-italiana) collegato al computer e una batteria nella pistola; il [pedale wireless](pedal/README.md#versione-italiana) e il [mirino video](scope/README.md#versione-italiana) sono facoltativi.

**Quanto è impegnativo?** Puoi seguire il progetto completo [PICON-AS](https://alessandro-satanassi.github.io/OpenFIRE-PICON-AS-ESP32/), con scocca da stampare in 3D, schemi di cablaggio e batteria ricaricabile, oppure costruire la tua pistola su una scheda di sviluppo ESP32-S3: bastano conoscenze di base di saldatura e cablaggio. Per il dongle, una chiavetta USB già pronta come la LILYGO T-Dongle-S3 richiede solo l'installazione del firmware, senza saldature ([guida dongle](dongle/README.md#versione-italiana)).

**Due strumenti web, due compiti:** il Web Flasher installa o aggiorna il firmware di ogni dispositivo, mentre la WebApp configura e prova la lightgun. Usa prima il Web Flasher, poi la WebApp; entrambi sono raccolti anche nel [portale del progetto](https://alessandro-satanassi.github.io/OpenFIRE-ESP32/?lang=it).

1. **Costruisci la lightgun:** una scheda ESP32-S3, una telecamera IR, un grilletto e, possibilmente, i pulsanti A e B ([requisiti hardware](lightgun/README.md#versione-italiana)). Componenti e link per l'acquisto sono sul [sito PICON-AS](https://alessandro-satanassi.github.io/OpenFIRE-PICON-AS-ESP32/). Annota l'esatta [variante della scheda](lightgun/README.md#variante-scheda), ad esempio N16R8.
2. **Installa il firmware** con il [Web Flasher](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebFlasher/?lang=it) in Chrome, Edge o Opera: scegli il dispositivo, la scheda e la sua variante. Per una scheda nuova, o per ripartire dalle impostazioni predefinite, scegli **Installazione Pulita**: cancella tutte le impostazioni e le calibrazioni.
3. **Apri la [WebApp](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebApp/?lang=it)** e collega la lightgun con un cavo USB dati ([come collegarsi](lightgun/src/README.md#configurazione-con-la-webapp)).
4. **Imposta pin e telecamera:** assegna i pulsanti e i pin della telecamera in **Layout Scheda**, scegli la telecamera in **Impostazioni Gun → Modello TELECAMERA** (dopo un'installazione pulita è DFRobot/Wii) e, se presente, abilita il display OLED; poi salva ([dettagli](lightgun/src/README.md#telecamera-display-e-impostazioni-di-avvio)).
5. **Monta i quattro emettitori IR** intorno allo schermo ([configurazione emettitori IR](lightgun/src/README.md#configurazione-emettitori-ir-italiano)).
6. **Calibra** ogni profilo che usi, poi salva ([come calibrare](lightgun/src/README.md#come-calibrare-italiano)).
7. **Prova** i pulsanti in **Gun Tests**, la telecamera con **Apri Tester telecamera IR...** e la mira con **Apri Prova puntamento...** ([modalità di test](lightgun/src/README.md#modalità-di-test-italiano)).
8. **Gioca** con il cavo USB, oppure senza fili: inserisci il [dongle](dongle/README.md#versione-italiana) e attendi circa 20 secondi, accendi il [pedale wireless](pedal/README.md#versione-italiana) se lo usi, poi accendi la pistola. [La prima partita](lightgun/src/README.md#la-prima-partita) spiega come uscire dalla configurazione e impostare i comandi del gioco. Per giocare in due, tre o quattro, vedi [più pistole](lightgun/src/README.md#modifica-dell-id-usb-per-pistole-multiple-italiano).
9. **Aggiungi il mirino video (facoltativo):** costruisci lo [Scope](scope/README.md#versione-italiana) e collegalo alla pistola, inserisci uno [Scope Dongle](scope_dongle/README.md#versione-italiana) nel computer, poi scarica ed esegui l'**OpenFIRE Scope Daemon** da **[https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest)**. Accendi la pistola: il mirino si associa da solo e mostra il gioco intorno alla tua mira. Su Windows, per vedere un gioco che non manda il suo video al demone, spunta **Cattura dello schermo attiva** nel menu dell'icona del demone, oppure fai partire la cattura da sola in **Impostazioni > Cattura dello schermo**; fino ad allora il mirino mostra `NO SIGNAL`. Su Linux e macOS il mirino mostra solo i giochi che mandano il loro video al demone. Cosa fare la prima volta e ogni volta che giochi, passo per passo: [Avvio rapido del mirino](scope/README.md#avvio-rapido).

Dopo la calibrazione, prova [OpenFIRE ShootingGallery](https://alessandro-satanassi.itch.io/openfire-shootinggallery), un mini-gioco pensato per la lightgun, giocabile online oppure scaricabile per Windows, Linux e macOS.

Se qualcosa non funziona, consulta [Problemi comuni](lightgun/src/README.md#problemi-comuni-italiano). Il [manuale operativo](lightgun/src/README.md#versione-italiana) spiega pulsanti, modalità pausa e profili.

## Prova il mirino video

| [<img src="docs/img/sniper_protocol_it.jpg" width="420" alt="OpenFIRE – Sniper Protocol, schermata iniziale">](https://github.com/alessandro-satanassi/OpenFIRE-SniperProtocol#italiano) | [<img src="docs/img/scope_3d.jpg" width="420" alt="Foto del mirino OpenFIRE stampato in 3D">](https://github.com/alessandro-satanassi/OpenFIRE-Scope-3D#-italiano) |
| :---: | :---: |
| **Gioca: OpenFIRE – Sniper Protocol** | **Costruisci: OpenFIRE-Scope-3D** |
| Uno sparatutto arcade gratuito, fatto per godersi fino in fondo il mirino video. Cerca la finestra giusta sullo schermo, poi guarda nel mirino per distinguere l'aggressore dall'ostaggio. | Il corpo del mirino, pronto da stampare in 3D. Si monta senza colla e si aggancia a una slitta Picatinny. Una guida passo passo ti porta dalla stampante al mirino finito. |
| **[Scarica il gioco](https://github.com/alessandro-satanassi/OpenFIRE-SniperProtocol/releases/latest)** · [Scopri il gioco](https://github.com/alessandro-satanassi/OpenFIRE-SniperProtocol#italiano) | **[Stampa e monta il mirino](https://github.com/alessandro-satanassi/OpenFIRE-Scope-3D#-italiano)** · [Collegamenti e firmware](scope/README.md#versione-italiana) |

**Non hai ancora il mirino? Puoi giocare già adesso.** Il gioco funziona anche con la sola pistola o con il solo mouse: in quel caso il mirino compare sul monitor. È per Windows, Linux e macOS. Con una pistola OpenFIRE, rinculo, vibrazione, LED e munizioni sul display seguono il gioco senza installare MAMEHOOKER. Per giocare con il mirino sulla pistola bastano [tre passi](scope/README.md#provalo-con-sniper-protocol).

## Caratteristiche e Funzionalità Principali
Il firmware trasforma il microcontrollore in un controller per lightgun completo, con le funzionalità del progetto originale:

* **Tracciamento IR avanzato:** quattro punti a infrarossi con correzione prospettica in tempo reale, così la mira resta precisa anche quando non sei esattamente di fronte allo schermo. Sono supportati i layout a doppia barra (Square, consigliato) e a rombo (Diamond).
* **Supporto completo delle periferiche:** rinculo e vibrazione (solenoide e motore rumble), controllo della temperatura del solenoide con un sensore TMP36, e illuminazione con LED NeoPixel WS2812B o RGB.
* **Ingressi flessibili e mappatura:** tastiera, mouse a posizionamento assoluto a 5 pulsanti e gamepad dual-stick con D-pad, tutti contemporaneamente, con ogni pulsante liberamente rimappabile.
* **WebApp e memoria interna:** configura e prova la lightgun con la **[WebApp OpenFIRE ESP32](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebApp/?lang=it)** online o integrata. Profili di calibrazione e impostazioni sono salvati nella pistola; salva prima di scollegarla o spegnerla.
* **Display OLED:** un display I2C SSD1306 per il menu di pausa, la guida alla calibrazione, lo stato della connessione e i contatori di vite e munizioni.
* **Ampia compatibilità:** funziona con i programmi di force feedback per PC (come MAMEHOOKER, The Hook Of The Reaper e QMamehook) e con MiSTer FPGA.

In più, il porting per ESP32 offre:

<p align="center">
  <img src="lightgun/docs/img/webapp_board_layout.png" alt="WebApp OpenFIRE ESP32, scheda Layout Scheda" width="80%">
</p>

* **Configurazione nel browser:** la **[WebApp OpenFIRE ESP32](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebApp/?lang=it)** mappa pin e pulsanti, sceglie la telecamera, calibra i profili e prova la lightgun, senza installare nulla. Usala online tramite il cavo USB o il dongle associato, oppure tieni premuto **B all'accensione per circa 2 secondi** per avviare la WebApp contenuta nella pistola, raggiungibile via Wi-Fi o rete USB, anche da telefono.
* **Aggiornamento del firmware senza aprire la pistola:** tieni premuti **Grilletto + A all'accensione per circa 2 secondi**, poi collega al computer la porta USB OTG della pistola e usa il Web Flasher. Gli aggiornamenti normali mantengono impostazioni e calibrazioni; un'installazione pulita le cancella. Usa firmware della stessa release per lightgun, dongle, pedale, scope e scope dongle.
* **Tre telecamere in un solo firmware:** DFRobot SEN0158 / Wii Cam, PixArt PAJ7025R2 e la grandangolare PAJ7025R3, da scegliere nella WebApp. Il firmware corregge la distorsione della lente grandangolare, e **Impostazioni Gun → Modello TELECAMERA → Affina lente...** misura la lente della tua telecamera passando la pistola sullo schermo (da fare prima di calibrare).
* **Calibrazione con i quattro angoli:** dieci bersagli, compresi gli angoli dello schermo, perché la mira resti sul bersaglio su tutto lo schermo. Nella WebApp il mirino è verde quando la telecamera vede bene tutti e quattro gli emettitori, arancione quando uno è debole e rosso quando ne manca uno, e il tiro viene rifiutato finché un emettitore non è visto o la pistola è troppo ruotata. Dalla pistola, il cursore disegna un piccolo cerchio su ogni bersaglio e il display OLED mostra dove si trova il bersaglio.
* **Calibrazione tollerante:** quando non puoi allontanarti abbastanza, l'opzione **Calibrazione tollerante** accetta meno emettitori ai bordi e agli angoli ([come funziona](lightgun/src/README.md#calibrazione-tollerante-italiano)). La calibrazione standard resta quella predefinita e la più precisa.
* **Posizionamento degli emettitori:** oltre al rettangolo verticale consigliato, il layout Square funziona anche con i LED agli angoli dello schermo. L'assistente di allineamento posiziona i LED per la massima precisione alla tua distanza di gioco, e il test della telecamera IR mostra dimensione e luminosità di ogni punto luminoso.
* **Correzione della parallasse:** per le pistole con la telecamera sotto il mirino, la mira resta sul bersaglio quando giochi più vicino o più lontano dallo schermo rispetto a dove hai calibrato.
* **Prove:** **Apri Prova puntamento...** controlla insieme mira, pulsanti e rinculo su una griglia a schermo intero, e **Misura polling rate** mostra quante volte la pistola invia la mira al computer, via cavo o tramite il dongle (circa 209 volte al secondo).
* **Risparmio energetico wireless:** a batteria la pistola va in standby dopo 15 minuti senza uso (oppure 5, 30, 60 minuti, o mai), e il mirino si addormenta con lei; premi il grilletto per riprendere, ancora associata. Il pedale spegne la radio dopo 15 minuti senza pressioni e si risveglia con una pressione.
* **Potenza di trasmissione wireless:** da 2 a 20 dBm, in **Impostazioni Gun → Input / Output** (visibile con **Visualizza > Mostra Impostazioni Non Sicure**).
* **Modalità di uscita dal menu di pausa:** passa da mouse assoluto a gamepad (mira sullo stick destro o sinistro) mentre giochi, dal Simple Pause Menu oppure con Select + Su / Select + Giù nella modalità pausa Hotkey.
* **Ingressi normalmente chiusi (NC):** pulsanti, pedali e interruttori con contatto normalmente chiuso, come il caricatore Blamcon Vyper, funzionano spuntando **NC** accanto al loro pin in **Layout Scheda**.
* **Mirino video:** un display rotondo sulla pistola mostra il gioco ingrandito intorno alla mira, fino a 60 fotogrammi al secondo, con l'immagine che resta dritta quando inclini la pistola ([guida dello scope](scope/README.md#versione-italiana)).

[Apri il portale dell'ecosistema](https://alessandro-satanassi.github.io/OpenFIRE-ESP32/?lang=it) per configurazione, installazione firmware e download.

## Filosofia del Progetto e Porting

<details>
<summary>Origini e sviluppo del porting ESP32</summary>

Questo porting rende disponibile una lightgun open source completa su una scheda capace di funzionare anche senza cavi. È sviluppato con PlatformIO e, a parte il collegamento senza fili, resta molto vicino al codice originale del TeamOpenFIRE:

* **Wireless trasparente:** pistola e dongle comunicano direttamente via ESP-NOW e il computer vede un normale dispositivo USB, senza latenza percepibile e senza driver o programmi aggiuntivi.
* **Tracciamento affinato:** i calcoli dei layout Square e Diamond sono stati rielaborati per un puntatore molto stabile anche vicino allo schermo e con la pistola inclinata sul proprio asse. Quando questi miglioramenti avranno dato buona prova di sé, è mia intenzione proporli al progetto originale con una Pull Request, perché ne possa beneficiare tutta la community di OpenFIRE.
* **Fedele all'originale:** a parte gli adattamenti per ESP32 e il collegamento radio, la logica di controllo segue la versione ufficiale, così miglioramenti e correzioni del TeamOpenFIRE possono continuare a confluire in questo porting.

Un ringraziamento speciale al TeamOpenFIRE per l'eccellente lavoro sul firmware originale: l'architettura di base è merito loro, e a loro va la nostra gratitudine per aver reso disponibile a tutti un sistema così avanzato.

</details>

## Microcontrollori Supportati
Il progetto è sviluppato e provato per l'**ESP32-S3**, che supporta tutte le funzionalità, compresi il collegamento wireless ESP-NOW e la porta USB OTG con cui la pistola si presenta al computer *(ad esempio ESP32-S3-WROOM1-DevKitC-1, Waveshare ESP32-S3-PICO, Waveshare ESP32-S3-ZERO, LILYGO T-Dongle-S3, ESP32-S3 Pocket Dongle S3)*. Il mirino video e il suo Scope Dongle usano l'**ESP32-C5**, per la sua radio Wi-Fi 6 a 5 GHz *(Waveshare ESP32-C5-ZERO, LILYGO T-Dongle-C5)*.

Per la costruzione più semplice si consigliano queste schede:

| Dispositivo | Schede Consigliate | Utilizzo |
| :--- | :---: | :--- |
| **Lightgun** | <img src="docs/board_scheme/ESP32S3-Devkit-C.svg" width="44%"> <img src="docs/board_scheme/esp32-s3-pico.svg" width="40%"> | **ESP32-S3-DevKitC-1 / Waveshare S3-PICO**<br>Ideali dentro la scocca della pistola, con tanti pin per tutti i pulsanti, la telecamera e i dispositivi di feedback. |
| **Dongle** | <img src="docs/board_scheme/LILYGO-T-Dongle-S3-ESP32-S3.svg" width="45%"> <img src="docs/board_scheme/esp32-s3-pocket-dongle-s3.svg" width="45%"> | **LILYGO T-Dongle-S3 / Pocket Dongle S3**<br>Chiavette già pronte con connettore USB integrato: si inseriscono direttamente nel computer, senza cavi né saldature. |
| **Pedale** | <img src="docs/board_scheme/esp32-s3-zero.svg" width="45%"> | **Waveshare ESP32-S3-ZERO**<br>Piccolissima, entra in un pedale, dove lo spazio è poco e servono pochi pin. |
| **Scope** | <img src="docs/board_scheme/esp32-c5-zero.svg" width="45%"> | **Waveshare ESP32-C5-ZERO**<br>Piccolissima, entra sulla pistola dietro il display rotondo del mirino. |
| **Scope Dongle** | <img src="docs/board_scheme/LILYGO-T-Dongle-C5.svg" width="45%"> <img src="docs/board_scheme/esp32-c5-zero.svg" width="40%"> | **LILYGO T-Dongle-C5 / Waveshare ESP32-C5-ZERO**<br>La chiavetta LILYGO si inserisce direttamente nel computer e ha già il suo display; la scheda Waveshare si collega con un cavo USB-C. |

**Qualsiasi scheda ESP32-S3 standard, qualsiasi ruolo:** a parte le chiavette USB (LILYGO T-Dongle-S3, Pocket Dongle S3), fatte per essere inserite nel computer come ricevitori, una ESP32-S3 DevKitC-1, S3-PICO o S3-ZERO si può usare per la lightgun, per il pedale o anche per un dongle autocostruito con un cavo USB. Lo Scope e lo Scope Dongle richiedono invece una scheda ESP32-C5 (Waveshare ESP32-C5-ZERO, oppure la LILYGO T-Dongle-C5 per lo Scope Dongle). La guida di ogni modulo mostra i collegamenti.

> *Schede RP2040: il firmware può ancora essere compilato per le schede RP2040 originali, ma solo per il gioco via cavo USB. Lo sviluppo e tutte le funzionalità wireless sono concentrati sull'ESP32-S3.*

## Architettura del Sistema
Il progetto è composto da cinque parti, ognuna con la sua guida:

<p align="center">
  <img src="docs/img/architecture_it.png" alt="Architettura del sistema: il pedale wireless (facoltativo) si collega alla lightgun via ESP-NOW, la lightgun via ESP-NOW al dongle, inserito nel PC tramite USB; nel gioco via cavo la lightgun è collegata direttamente al PC con il cavo USB; il mirino video (facoltativo) è collegato con fili alla lightgun e riceve il video via Wi-Fi 5 GHz dallo Scope Dongle, inserito via USB nel PC dove gira lo Scope Daemon" width="100%">
</p>

Nel gioco senza fili il pedale comunica con la lightgun e la lightgun con il dongle inserito nel PC. Nel gioco via cavo la lightgun è collegata direttamente al PC con il cavo USB. Il mirino video funziona allo stesso modo in entrambi i casi: ha il suo Scope Dongle e il suo collegamento radio.

1. ***Lightgun Firmware***
   Il cuore del sistema: telecamera, pulsanti e dispositivi di feedback (solenoide, rumble, LED), via cavo o senza fili.
   Guida: **[Cartella Lightgun](lightgun/README.md#versione-italiana)**

2. ***Dongle Ricevitore***
   Il ponte invisibile tra la lightgun e il PC: riceve i dati della pistola via ESP-NOW e li presenta al computer come normali dispositivi USB.
   Guida: **[Cartella Dongle](dongle/README.md#versione-italiana)**

3. ***Pedale Wireless***
   Facoltativo, ma fondamentale per i cover shooter come Time Crisis. Comunica direttamente con la pistola con una latenza bassissima, senza cavi sul pavimento.
   Guida: **[Cartella Pedal](pedal/README.md#versione-italiana)**

4. ***Mirino Video (Scope)***
   Facoltativo: un display rotondo sulla pistola che mostra il gioco ingrandito intorno alla mira, collegato alla pistola con quattro fili (alimentazione e dati).
   Guida: **[Cartella Scope](scope/README.md#versione-italiana)**

5. ***Scope Dongle e OpenFIRE Scope Daemon***
   Lo Scope Dongle, inserito nel computer, invia il video al mirino tramite Wi-Fi a 5 GHz. Il video arriva dall'**[OpenFIRE Scope Daemon](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon#versione-italiana)**, un programma gratuito che gira sul PC (Windows, Linux e macOS): prende dallo schermo l'immagine intorno al punto di mira (su Windows) oppure la riceve dai giochi che supportano il mirino.
   Guida: **[Cartella Scope Dongle](scope_dongle/README.md#versione-italiana)** · Download: **[https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon/releases/latest)**

## Installazione Rapida (Web Flasher)

Il modo consigliato per installare o aggiornare il firmware di qualsiasi modulo (Lightgun, Dongle, Pedale, Scope o Scope Dongle) è il Web Flasher. Niente driver e niente programmi: funziona tutto nel browser.

* **Requisiti:** un computer con Google Chrome, Microsoft Edge o Opera.

**[AVVIA OPENFIRE ESP32 WEB FLASHER](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebFlasher/?lang=it)**

> **Per utenti esperti:** se il tuo browser non supporta il Web Flasher, o preferisci la riga di comando, la guida di ogni modulo spiega come installare manualmente i file `.bin`.

## Gestione della Connettività
La pistola sceglie da sola il collegamento:

* **Cavo USB:** se all'accensione la pistola è collegata al computer con un cavo USB dati, gioca via cavo e spegne la radio.
* **Senza fili:** senza il cavo, la pistola cerca il suo dongle e si associa automaticamente; il dongle ha già scelto il canale radio con meno interferenze. Se **Pedale wireless** è attivo, la pistola cerca poi il pedale per 10 secondi. Da quel momento il computer vede la pistola esattamente come se fosse collegata via cavo.
* **Riconnessione rapida:** se spegni e riaccendi solo la pistola, si ricollega quasi all'istante al dongle e al pedale a cui era associata, purché siano rimasti accesi. Dopo aver riavviato il dongle, riavvia anche il pedale wireless, se utilizzato, e poi la pistola: il dongle potrebbe aver scelto un canale radio diverso. Se riavvii soltanto il pedale, riavvia anche la pistola.
* **Stato a colpo d'occhio:** i display di pistola e dongle mostrano icone per tipo e stato del collegamento; il pedale usa i suoi 4 LED.
* **Mirino video:** lo scope riceve dalla pistola il numero di giocatore e si associa da solo a uno Scope Dongle libero su un canale a 5 GHz, separato dal collegamento della pistola. Resta associato a quello finché non vengono riavviati entrambi ([guida dello scope](scope/README.md#versione-italiana)).

La [guida lightgun](lightgun/README.md#versione-italiana) descrive la sequenza di avvio passo per passo.

## Progetto Hardware PICON-AS
Per costruire una lightgun completamente senza fili e a batteria per questo firmware c'è il progetto di riferimento **PICON-AS**: una lightgun derivata da PICON-OG, pensata per una batteria Li-ion 21700 ricaricabile e per l'ecosistema wireless. Include istruzioni di montaggio dettagliate, file STL per la stampa 3D e schemi elettrici.

Manuale hardware: **[Sito Documentazione PICON-AS](https://alessandro-satanassi.github.io/OpenFIRE-PICON-AS-ESP32/)**

> [!NOTE]
> Il sito è già utilizzabile e i contenuti tecnici sono corretti; restano da completare alcune sezioni delle istruzioni. Per ora è solo in italiano e sarà tradotto in inglese quando sarà completo.

## Approfondimenti

- [Manuale operativo](lightgun/src/README.md#versione-italiana): pulsanti, modalità pausa, calibrazione, profili, problemi comuni e limiti noti.
- [Documentazione MAMEHOOKER](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/wiki/MAMEHOOKER_Documentation_IT): come impostare il force feedback guidato dal gioco.
- [Comandi seriali OpenFIRE](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/wiki/Serial_Commands_OpenFIRE_IT): i comandi che la pistola accetta dai programmi di force feedback.
- [Mirino video](scope/README.md#versione-italiana) e [Scope Dongle](scope_dongle/README.md#versione-italiana): costruzione, installazione e uso del mirino.
- [OpenFIRE Scope Daemon](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon#versione-italiana): il programma per PC che invia il video ai mirini; per chi sviluppa giochi, spiega anche come inviare il video da un gioco.
- [Guida alla compilazione](lightgun/docs/COMPILING.md#versione-italiana): per gli sviluppatori che vogliono compilare da sé il firmware.

<a id="community-support-italiano"></a>

## Community e Supporto

A seconda dell'aiuto che ti serve, puoi unirti a due community su Discord:

* **Server Ufficiale OpenFIRE:** il punto di riferimento per il firmware. Per domande sul software, problemi tecnici o novità, è il posto giusto. **Visita il canale `#software-ports`**, dedicato ai porting come questo per ESP32.
<br><a href="https://discord.gg/G8XMdCR5pf"><img src="https://img.shields.io/badge/Discord-OpenFIRE%20Official-5865F2?style=for-the-badge&logo=discord&logoColor=white" alt="OpenFIRE Discord"></a>

* **DIY Lightgun Builders:** il posto per consigli sulla costruzione dell'hardware, la stampa 3D e le saldature, o per mostrare la tua PICON-AS finita (c'è un canale dedicato, **`#Picon-AS`**).
<br><a href="https://discord.gg/8fm4YUxEsa"><img src="https://img.shields.io/badge/Discord-Hardware%20&%20Builds-5865F2?style=for-the-badge&logo=discord&logoColor=white" alt="Builders Discord"></a>

**Siti utili:**
* [Portale OpenFIRE ESP32](https://alessandro-satanassi.github.io/OpenFIRE-ESP32/?lang=it)
* [WebApp OpenFIRE ESP32 (configurazione)](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-WebApp/?lang=it)
* [OpenFIRE Firmware (Sito Ufficiale)](https://openfirelightgun.org/)
* [OpenFIRE ESP32 Tools (App desktop e altri download)](https://alessandro-satanassi.github.io/OpenFIRE-ESP32-Tools/?lang=it)
* [DIY Lightgun](https://diylightgun.com/lightguns/?pt=lightgun)
* [Picon-AS (Sito della lightgun Picon-AS)](https://alessandro-satanassi.github.io/OpenFIRE-PICON-AS-ESP32/)

**Repository GitHub correlati:**
* [OpenFIRE Firmware ESP32 (questo repository)](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32)
* [OpenFIRE Scope Daemon (il programma per PC del mirino video)](https://github.com/alessandro-satanassi/OpenFIRE-Scope-Daemon#versione-italiana)
* [OpenFIRE Firmware (originale, RP2040)](https://github.com/TeamOpenFIRE/OpenFIRE-Firmware)
* [OpenFIRE App (progetto originale, non l'App di configurazione ESP32)](https://github.com/TeamOpenFIRE/OpenFIRE-App)
* [OpenFIRE Boards (per sviluppatori che vogliono aggiungere una nuova board al progetto)](https://github.com/TeamOpenFIRE/OpenFIRE-Boards)

## Sponsorizzazione e Supporto

Un ringraziamento speciale a **[PCBWay](https://www.pcbway.com)** per aver sponsorizzato lo sviluppo hardware di questo progetto. La loro produzione professionale di PCB è stata fondamentale per trasformare i nostri schemi in schede affidabili e di alta qualità.

Abbiamo scelto PCBWay per:
* **Precisione di produzione:** ottima qualità del solder mask e della serigrafia, anche su progetti ad alta densità.
* **Affidabilità:** qualità costante tra lotti diversi.
* **Prototipazione rapida:** tempi di realizzazione brevi, che hanno accelerato molto la nostra fase di test.

<p align="left">
  <a href="https://www.pcbway.com">
    <img src="lightgun/docs/img/pcbway-logo.png" alt="PCBWay - Prototipazione e Produzione PCB" width="200">
  </a>
</p>

## Crediti e Ringraziamenti

### Team Originale e Contributori di OpenFIRE
Un ringraziamento speciale agli autori originali e alla community di OpenFIRE, senza i quali questo porting e le sue aggiunte (dongle, pedale e mirino video) non sarebbero mai esistiti:
* **That One Seong** (`SeongsSeongs@gmail.com`): sviluppatore principale e coordinatore del progetto OpenFIRE.
* **Samuel Ballantyne (Samco)** (`samuelballantyne@hotmail.com`): per il suo progetto originale SAMCO, il magnifico branding OpenFIRE e il sistema di tracciamento basato sulla prospettiva.
* **Mike Lynch (Prow7)**: per il suo fork migliorato di SAMCO, base della modalità pausa e del sistema di salvataggio.
* **Odwalla-J, mrkylegp, RG2020 & lemmingDev**: per la consulenza in fase di pre-release, la ricerca dei bug e i feedback.
* **Tutti i tester di IR-GUN4ALL**: per i primi feedback e le richieste di nuove funzionalità. Tutto questo non sarebbe successo senza di voi!
* **Chris Young**: per la sua libreria compatibile TinyUSB (ora parte di `TinyUSB_Devices`).

### Contributori al Porting per ESP32
Un enorme grazie a chi ha sostenuto personalmente lo sviluppo e i test di questo porting per ESP32:
* **Reverse Cosmos**: per il prezioso aiuto e il tempo dedicato ai test del firmware OpenFIRE ESP32.
* **VINNY!**: per aver progettato la parte meccanica e i file .stl del pedale wireless.
* **Alextrical**: per aver progettato i PCB delle telecamere PixArt PAJ7025R2 e PixArt PAJ7025R3.

## Licenza, Uso Commerciale e Fork

Il firmware scaricato dai canali ufficiali è **gratuito**; non serve acquistare una licenza per usarlo. Distribuzione e modifica sono regolate dalla [licenza GNU LGPL inclusa nel repository](https://github.com/alessandro-satanassi/OpenFIRE-Firmware-ESP32/blob/main/LICENSE). Chiediamo inoltre a chi si basa su questo lavoro di rispettare queste indicazioni:

* **No al rebranding:** i fork creati solo per fare "rebranding" (cambiare nome e logo per presentare il progetto come proprio) sono fortemente **SCONSIGLIATI**. Chiediamo ai fork di mantenere il nome OpenFIRE e citare sia gli autori originali del core (That One Seong, Samco, Prow7) sia l'autore di questo porting ESP32 wireless (Alessandro Satanassi).

* **Integrazioni commerciali:** chiediamo a chi realizza prodotti che usano questo firmware (ad esempio lightgun pre-assemblate in vendita) di dichiararlo chiaramente e citare sia gli autori del core sia l'autore del porting. Invitiamo inoltre chi trae profitto da questo lavoro volontario a considerare una donazione o una sponsorizzazione.
  * Per richieste commerciali, collaborazioni o licenze riguardanti questo **porting ESP32 e l'ecosistema wireless (dongle, pedale e mirino video)**, contatta *Alessandro Satanassi* (`alessandro@cittini.it`).
  * Per richieste commerciali o di licenza riguardanti il **core originale di OpenFIRE**, apri una discussione nella sezione Discussions del [repository originale](https://github.com/TeamOpenFIRE/OpenFIRE-Firmware) oppure contatta *That One Seong* (`SeongsSeongs@gmail.com`) e/o *Samuel Ballantyne* (`samuelballantyne@hotmail.com`).

* **Conformità GNU LGPL:** chi redistribuisce il firmware, originale o modificato, deve rispettarne la licenza, comprese le condizioni relative alle note di copyright e all'accesso al codice sorgente corrispondente. Le condizioni complete sono nel file `LICENSE`.

* **Download ufficiali:** scarica il firmware dalla pagina Releases di questo progetto o dal Web Flasher. Hardware, assemblaggio e assistenza a pagamento sono servizi distinti dal firmware ufficiale, disponibile gratuitamente.

---
![BannerDark](lightgun/docs/of_bannerLoD.png#gh-dark-mode-only)![BannerLight](lightgun/docs/of_bannerDoL.png#gh-light-mode-only)

