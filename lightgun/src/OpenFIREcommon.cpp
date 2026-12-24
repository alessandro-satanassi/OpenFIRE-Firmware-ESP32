/*!
 * @file OpenFIREcommon.h
 * @brief Shared methods used throughout the OpenFIRE project.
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
#include <Wire.h>
#include <limits>
#include <cmath>



#include "OpenFIREcommon.h"
#include "OpenFIREFeedback.h"
#include "OpenFIRElights.h"
#include "OpenFIREserial.h"
#include "OpenFIREusbnet.h"
#include "OpenFIREscope.h"

// Roll of the gun around the barrel during calibration. The Square identifies its four emitters
// by height (the top pair, then the bottom pair), which holds while the roll stays below the
// diagonal of their rectangle, atan(short side / long side); beyond it top and side swap with no
// other sign: the roll then reads as the real one minus 90 degrees and the two sides swap. The
// same angle with the sides swapped, so a swapped frame reads as too rolled up to a real roll of
// 90 degrees minus that angle. The Diamond gets the same limit from its two diagonals.
// share = 1: the frame can be used (the calibration readings); share = 1/2: a target shot is
// taken, with a wide margin for the player (about 15 degrees with the emitters at the corners or
// at the edge centres of a 16:9 screen, about 18 of a 4:3 one); between the two the readings go
// on, so a shot taken just after straightening the gun has its whole history.
// Measured on the frame itself, nothing to set. Only a frame with all four emitters seen is
// judged (a missing emitter keeps its own handling).
// CaliTrackerRollWithin: the same limit on the tracker geometry whatever the emitters seen (the
// tracker rebuilds the missing ones), for the tolerant calibration.
static bool CaliTrackerRollWithin(float share)
{
    const bool diamond = OF_Prefs::profiles[OF_Prefs::currentProfile].irLayout;
    const float w = fabsf(diamond ? FW_Common::OpenFIREdiamond.W() : FW_Common::OpenFIREsquare.W());
    const float h = fabsf(diamond ? FW_Common::OpenFIREdiamond.H() : FW_Common::OpenFIREsquare.H());
    const float roll = diamond ? FW_Common::OpenFIREdiamond.Ang() : FW_Common::OpenFIREsquare.Ang();
    return fabsf(roll) <= share*atan2f(fminf(w, h), fmaxf(w, h));
}

static bool CaliRollWithin(float share)
{
    if((OpenFIRECamera::Seen() & 15) != 15)
        return true;
    return CaliTrackerRollWithin(share);
}

#if defined(USE_SQUARE_ADVANCED) && defined(USE_DIAMOND_ADVANCED) && defined(USE_PERSPECTIVE_ADVANCED)
    #define OPENFIRE_CALIBRATION_REFINEMENT
    #include <OpenFIRE_Calibration.h>
    #include <new>

namespace {
OpenFIRECalibration::Session* calibrationSession = nullptr;
bool calibrationTolerant = false;   // the session takes frames with two or three emitters seen

// Session storage is temporary and outside the small task stack. Allocation
// failure keeps the existing calibration; every exit (including goto) frees it.
struct CalibrationScope {
    CalibrationScope(const CameraProfile& profile, bool diamond, bool tolerant)
        : session(new(std::nothrow) OpenFIRECalibration::Session(profile,diamond,tolerant)) {
        calibrationSession = session;
        calibrationTolerant = session && tolerant;
    }
    ~CalibrationScope() { calibrationSession = nullptr; calibrationTolerant = false; delete session; }
    OpenFIRECalibration::Session* const session;
    CalibrationScope(const CalibrationScope&) = delete;
    CalibrationScope& operator=(const CalibrationScope&) = delete;
};

__attribute__((noinline)) void CaptureCalibrationFrame() {
    if(!calibrationSession) return;
    const bool diamond = OF_Prefs::profiles[OF_Prefs::currentProfile].irLayout;
    const CameraProfile& p = OpenFIRECamera::Profile();
    int32_t xy[8];
    // A frame with the emitters swapped by the roll is left out too (CaliRollWithin).
    bool valid = (OpenFIRECamera::Seen() & 15) == 15 && CaliRollWithin(1) &&
        (diamond ? FW_Common::OpenFIREdiamond.calibrationPoints(xy)
                 : FW_Common::OpenFIREsquare.calibrationPoints(xy));
    // A tracker may reject a frame and retain its old geometry. Accept only
    // four distinct, exact matches to THIS successful camera read.
    uint8_t used = 0;
    for(uint8_t i = 0; valid && i < 4; ++i) {
        bool matched = false;
        for(uint8_t j = 0; j < 4; ++j) if(!(used & (1u << j))) {
            const int32_t x = (diamond ? OpenFIRECamera::XPositions()[j]
                                       : p.camMaxX-OpenFIRECamera::XPositions()[j])*p.camToMouseMult;
            const int32_t y = OpenFIRECamera::YPositions()[j]*p.camToMouseMult;
            if(xy[2*i] == x && xy[2*i+1] == y) {used |= 1u << j;matched = true;break;}
        }
        valid = matched;
    }
    // Tolerant calibration: a frame with two or three emitters seen, the others rebuilt by the
    // tracker in this same frame, with the same roll limit. Each emitter seen must be exactly one
    // vertex of THIS camera read; those vertices are the measured ones.
    uint8_t measured = 0x0F;
    if(!valid && calibrationTolerant) {
        const unsigned int seen = OpenFIRECamera::Seen() & 15;
        const uint8_t seenCount = (seen & 1) + ((seen >> 1) & 1) + ((seen >> 2) & 1) + ((seen >> 3) & 1);
        uint8_t trackerCount = 0;
        valid = seenCount >= 2 && seenCount <= 3 && CaliTrackerRollWithin(1) &&
            (diamond ? FW_Common::OpenFIREdiamond.calibrationPointsTolerant(xy,trackerCount)
                     : FW_Common::OpenFIREsquare.calibrationPointsTolerant(xy,trackerCount)) &&
            trackerCount == seenCount;
        measured = 0;
        for(uint8_t j = 0; valid && j < 4; ++j) if(seen & (1u << j)) {
            const int32_t x = (diamond ? OpenFIRECamera::XPositions()[j]
                                       : p.camMaxX-OpenFIRECamera::XPositions()[j])*p.camToMouseMult;
            const int32_t y = OpenFIRECamera::YPositions()[j]*p.camToMouseMult;
            bool matched = false;
            for(uint8_t i = 0; i < 4; ++i) if(!(measured & (1u << i)) && xy[2*i] == x && xy[2*i+1] == y) {
                measured |= 1u << i;matched = true;break;
            }
            valid = matched;
        }
    }
    if(valid) calibrationSession->observe(xy,micros(),measured);
    else calibrationSession->invalidate();
}

// WebApp lens refinement: the measured vertices of this frame (tracker identities, before the
// spring and the filters), with the same checks as CaptureCalibrationFrame(): four emitters
// seen, roll within the limit that keeps their identities, and four distinct, exact matches to
// THIS camera read. false = the frame must not be used for the lens fit.
bool LensMeasuredVertices(bool diamond, int32_t (&vx)[4], int32_t (&vy)[4]) {
    const CameraProfile& p = OpenFIRECamera::Profile();
    int32_t xy[8];
    if((OpenFIRECamera::Seen() & 15) != 15 || !CaliRollWithin(1) ||
       !(diamond ? FW_Common::OpenFIREdiamond.calibrationPoints(xy)
                 : FW_Common::OpenFIREsquare.calibrationPoints(xy)))
        return false;
    uint8_t used = 0;
    for(uint8_t i = 0; i < 4; ++i) {
        bool matched = false;
        for(uint8_t j = 0; j < 4; ++j) if(!(used & (1u << j))) {
            const int32_t x = (diamond ? OpenFIRECamera::XPositions()[j]
                                       : p.camMaxX-OpenFIRECamera::XPositions()[j])*p.camToMouseMult;
            const int32_t y = OpenFIRECamera::YPositions()[j]*p.camToMouseMult;
            if(xy[2*i] == x && xy[2*i+1] == y) {used |= 1u << j;matched = true;break;}
        }
        if(!matched) return false;
    }
    for(uint8_t i = 0; i < 4; ++i) { vx[i] = xy[2*i]; vy[i] = xy[2*i+1]; }
    return true;
}

// Profile fields of the LED shape measured with the corner shots.
OpenFIRECalibration::Shape ProfileShape(const OF_Prefs::ProfileData_t& profile) {
    return {profile.skewX, profile.skewY, profile.keystoneX, profile.keystoneY};
}
void SetProfileShape(OF_Prefs::ProfileData_t& profile, const OpenFIRECalibration::Shape& shape) {
    profile.skewX = shape.skewX; profile.skewY = shape.skewY;
    profile.keystoneX = shape.keystoneX; profile.keystoneY = shape.keystoneY;
}
} // namespace
#endif

#ifdef ARDUINO_ARCH_ESP32
    #include "esp32-hal-tinyusb.h"
#endif

// ============ [ESP32_PORT] ============
// Definition of Serial for managing wireless serial connections / redifinizione di Serial per gestire le connessione wireless seriali
#ifdef OPENFIRE_WIRELESS_ENABLE
    extern Stream* Serial_OpenFIRE_Stream;
    #ifdef Serial
        #define AUX_SERIAL Serial
        #undef Serial
    #endif
    #define Serial (*Serial_OpenFIRE_Stream)
#endif // OPENFIRE_WIRELESS_ENABLE
// ============ [ESP32_PORT] ============
// End definition of Serial for managing wireless serial connections / fine redifinizione di Serial per gestire le connessione wireless seriali

#ifdef ARDUINO_ARCH_ESP32  // [ESP32_PORT]
    #define delay(ms) vTaskDelay(pdMS_TO_TICKS(ms))                    
#endif //ARDUINO_ARCH_ESP32

#ifdef ARDUINO_ARCH_ESP32
    ESP32FIFO esp32_fifo(8);
#endif // ARDUINO_ARCH_ESP32



// Button runtime storage, used only in this source file.
static LightgunButtonsStatic<ButtonCount> lgbData;

// Button object instance.
LightgunButtons FW_Common::buttons(lgbData, ButtonCount);

void FW_Common::RebootToBootloader()
{
    #ifdef USES_DISPLAY
    if(OLED.display != nullptr) {
        OLED.display->clearDisplay();
        OLED.display->setTextColor(WHITE, BLACK);
        OLED.display->setTextSize(1);

        FW_Common::OLED.display->setCursor(37, 16);
        FW_Common::OLED.display->print("Ready for");

        FW_Common::OLED.display->setCursor(40, 30);
        FW_Common::OLED.display->print("firmware");

        FW_Common::OLED.display->setCursor(46, 44);
        FW_Common::OLED.display->print("update");

        // Transfer the framebuffer to the OLED before rebooting.
        OLED.display->display();
    }
    #endif

    #ifdef ARDUINO_ARCH_ESP32
        #ifdef OPENFIRE_USB_NCM
            // Stop queued NCM work before the helper disables the USB PHY.
            if(OpenFIREUsbNetActive()) OpenFIREUsbDetach();
        #endif
        usb_persist_restart(RESTART_BOOTLOADER);
    #elif defined(ARDUINO_ARCH_RP2040)
        rp2040.rebootToBootloader();
    #endif
}

void FW_Common::FeedbackSet()
{
    #ifdef USES_RUMBLE
        if(OF_Prefs::pins[OF_Const::rumblePin] >= 0)
            pinMode(OF_Prefs::pins[OF_Const::rumblePin], OUTPUT);
        else OF_Prefs::toggles[OF_Const::rumble] = false;
    #endif // USES_RUMBLE

    #ifdef USES_SOLENOID
        if(OF_Prefs::pins[OF_Const::solenoidPin] >= 0)
            pinMode(OF_Prefs::pins[OF_Const::solenoidPin], OUTPUT);
        else OF_Prefs::toggles[OF_Const::solenoid] = false;
    #endif // USES_SOLENOID

    #ifdef USES_SWITCHES
        #ifdef USES_RUMBLE
            if(OF_Prefs::pins[OF_Const::rumbleSwitch] >= 0)
                pinMode(OF_Prefs::pins[OF_Const::rumbleSwitch], INPUT_PULLUP);
        #endif // USES_RUMBLE

        #ifdef USES_SOLENOID
            if(OF_Prefs::pins[OF_Const::solenoidSwitch] >= 0)
                pinMode(OF_Prefs::pins[OF_Const::solenoidSwitch], INPUT_PULLUP);
        #endif // USES_SOLENOID

        if(OF_Prefs::pins[OF_Const::autofireSwitch] >= 0)
            pinMode(OF_Prefs::pins[OF_Const::autofireSwitch], INPUT_PULLUP);
    #endif // USES_SWITCHES

    #ifdef USES_ANALOG
        analogReadResolution(12);
        #ifdef USES_TEMP
        if(OF_Prefs::pins[OF_Const::analogX] >= 0 && OF_Prefs::pins[OF_Const::analogY] >= 0 &&
           OF_Prefs::pins[OF_Const::analogX] != OF_Prefs::pins[OF_Const::analogY] &&
           OF_Prefs::pins[OF_Const::analogX] != OF_Prefs::pins[OF_Const::tempPin] &&
           OF_Prefs::pins[OF_Const::analogY] != OF_Prefs::pins[OF_Const::tempPin])
        #else
        if(OF_Prefs::pins[OF_Const::analogX] >= 0 && OF_Prefs::pins[OF_Const::analogY] >= 0 &&
           OF_Prefs::pins[OF_Const::analogX] != OF_Prefs::pins[OF_Const::analogY])
        #endif // USES_TEMP
            //pinMode(analogPinX, INPUT);
            //pinMode(analogPinY, INPUT);
            analogIsValid = true;
        else analogIsValid = false;
    #endif // USES_ANALOG

    #if defined(LED_ENABLE) && defined(FOURPIN_LED)
    if(OF_Prefs::pins[OF_Const::ledR] < 0 || OF_Prefs::pins[OF_Const::ledG] < 0 || OF_Prefs::pins[OF_Const::ledB] < 0)
        ledIsValid = false;
    else {
        pinMode(OF_Prefs::pins[OF_Const::ledR], OUTPUT);
        pinMode(OF_Prefs::pins[OF_Const::ledG], OUTPUT);
        pinMode(OF_Prefs::pins[OF_Const::ledB], OUTPUT);
        ledIsValid = true;
    }
    #endif // FOURPIN_LED

    #ifdef CUSTOM_NEOPIXEL
    if(OF_Prefs::pins[OF_Const::neoPixel] >= 0)
        OF_RGB::InitExternPixel(OF_Prefs::pins[OF_Const::neoPixel]);
    #endif // CUSTOM_NEOPIXEL

    #ifdef ARDUINO_ARCH_ESP32
    if (OF_Prefs::pins[OF_Const::periphSCL] >= 0 && OF_Prefs::pins[OF_Const::periphSDA] >= 0) {
    #else //rp2040
    if(OF_Prefs::pins[OF_Const::periphSCL] >= 0 && OF_Prefs::pins[OF_Const::periphSDA] >= 0 &&
       bitRead(OF_Prefs::pins[OF_Const::camSCL], 1) != bitRead(OF_Prefs::pins[OF_Const::periphSCL], 1) &&
       bitRead(OF_Prefs::pins[OF_Const::camSDA], 1) != bitRead(OF_Prefs::pins[OF_Const::periphSDA], 1)) {
    #endif
    #ifdef USES_DISPLAY
        // wrapper will manage display validity
        // check it's not using the camera's I2C line
        if(OF_Prefs::toggles[OF_Const::i2cOLED]) {
            if(!OLED.Begin()) { 
                if(OLED.display != nullptr) {
                    delete OLED.display; 
                    OLED.display = nullptr; 
                }
            }
        }
    #endif // USES_DISPLAY
    }
}

void FW_Common::PinsReset(const int8_t *pinMap)
{
    if(pinMap == nullptr)
        pinMap = OF_Prefs::pins;

    OpenFIRECamera::End();

    #ifdef USES_RUMBLE
        if(pinMap[OF_Const::rumblePin] >= 0)
            pinMode(pinMap[OF_Const::rumblePin], INPUT);
    #endif

    #ifdef USES_SOLENOID
        if(pinMap[OF_Const::solenoidPin] >= 0)
            pinMode(pinMap[OF_Const::solenoidPin], INPUT);
    #endif

    #ifdef USES_SWITCHES
        #ifdef USES_RUMBLE
            if(pinMap[OF_Const::rumbleSwitch] >= 0)
                pinMode(pinMap[OF_Const::rumbleSwitch], INPUT);
        #endif

        #ifdef USES_SOLENOID
            if(pinMap[OF_Const::solenoidSwitch] >= 0)
                pinMode(pinMap[OF_Const::solenoidSwitch], INPUT);
        #endif

        if(pinMap[OF_Const::autofireSwitch] >= 0)
            pinMode(pinMap[OF_Const::autofireSwitch], INPUT);
    #endif

    #ifdef LED_ENABLE
        // LedOff() uses OF_Prefs::pins. Call it only when that array still
        // describes the hardware currently active.
        if(pinMap == OF_Prefs::pins)
            OF_RGB::LedOff();

        #ifdef FOURPIN_LED
            if(ledIsValid) {
                if(pinMap[OF_Const::ledR] >= 0)
                    pinMode(pinMap[OF_Const::ledR], INPUT);
                if(pinMap[OF_Const::ledG] >= 0)
                    pinMode(pinMap[OF_Const::ledG], INPUT);
                if(pinMap[OF_Const::ledB] >= 0)
                    pinMode(pinMap[OF_Const::ledB], INPUT);
            }
            ledIsValid = false;
        #endif

        #ifdef CUSTOM_NEOPIXEL
            if(OF_RGB::externPixel != nullptr) {
                OF_RGB::externPixel->clear();
                OF_RGB::externPixel->show();
                delete OF_RGB::externPixel;
                OF_RGB::externPixel = nullptr;
            }
        #endif
    #endif

    #ifdef USES_DISPLAY
        if(OLED.display != nullptr)
            OLED.Stop();
    #endif
}

void FW_Common::CameraSet()
{
    if (!OpenFIRECamera::Begin()) {
        PrintIrError();
        return;
    }

    const CameraProfile& profile = OpenFIRECamera::Profile();

    OF_Prefs::InitProfileDefaults(profile);

    OpenFIREsquare.configure(profile);
    OpenFIREdiamond.configure(profile);
    OpenFIREper.configure(profile);

    #ifdef USE_MULTI_ONE_EURO_FILTER
        oef_multi.configure(profile);
    #endif

    OpenFIREper.source(
        OF_Prefs::profiles[OF_Prefs::currentProfile].adjX,
        OF_Prefs::profiles[OF_Prefs::currentProfile].adjY);
    OpenFIREper.deinit(0);
    
    camNotAvailable = false;
}



// Output the board starts with. The serial command M0xN and the pause menus can
// switch it until the board is switched off; 'E' (end of serial handoff) leaves it as it is.
void FW_Common::ApplyBootOutputMode()
{
    SetOutputMode(OF_Prefs::settings[OF_Const::bootOutputMode]);
}

// Also used by the pause menu; the serial M0xN command sets the same two fields.
void FW_Common::SetOutputMode(const uint32_t &mode)
{
    switch(mode) {
    case OF_Const::bootOutputGamepadRight:
        buttons.analogOutput = true;
        Gamepad16.stickRight = false;   // aim on the right stick, as M0x1 does
        break;
    case OF_Const::bootOutputGamepadLeft:
        buttons.analogOutput = true;
        Gamepad16.stickRight = true;    // aim on the left stick, as M0x1L does
        break;
    default:
        buttons.analogOutput = false;
        Gamepad16.stickRight = false;   // the physical stick goes back on the left
        break;
    }
}

uint8_t FW_Common::GetOutputMode()
{
    if(!buttons.analogOutput)
        return OF_Const::bootOutputMouse;
    return Gamepad16.stickRight ? OF_Const::bootOutputGamepadLeft : OF_Const::bootOutputGamepadRight;
}

void FW_Common::SetMode(const FW_Const::GunMode_e &newMode)
{
    #ifdef USE_SQUARE_ADVANCED
        OpenFIREsquare.setCalibrationMode(newMode == FW_Const::GunMode_Calibration);

        if(newMode != FW_Const::GunMode_Calibration && OF_Prefs::currentProfile < PROFILE_COUNT && !OF_Prefs::profiles[OF_Prefs::currentProfile].irLayout)
            OpenFIREsquare.setWideLayout((OF_Prefs::profiles[OF_Prefs::currentProfile].TRled - OF_Prefs::profiles[OF_Prefs::currentProfile].TLled) > res_y);
    #endif

    if(gunMode == newMode)
        return;
    
    // exit current mode
    switch(gunMode) {
    case FW_Const::GunMode_Run:
        stateFlags |= FW_Const::StateFlag_PrintPreferences;
        // The input task is paused at the mode transition. Never replay a
        // pending actuator command when resuming from the device menu.
        #ifdef MAMEHOOKER
        OF_Serial::SuspendFeedback();
        #endif
        OF_FFB::FFBShutdown();
        buttons.ReleaseAll();
        buttons.ReportDisable();
        break;
    case FW_Const::GunMode_Pause:
        break;
    case FW_Const::GunMode_Docked:
        // Docked mode has no hardware resources that need explicit release.
        break;
    }
    
    // enter new mode
    gunMode = newMode;
    switch(newMode) {
    case FW_Const::GunMode_Run:
        // begin run mode with all 4 points seen
        lastSeen = 0x0F;

        #ifdef USES_DISPLAY
            #ifdef MAMEHOOKER
                OF_Serial::ServiceDisplay(true);
            #else
                OLED.ScreenModeChange(ExtDisplay::Screen_Normal, buttons.analogOutput);
            #endif

            OLED.TopPanelUpdate("Prof: ", OF_Prefs::profiles[OF_Prefs::currentProfile].name);
        #endif // USES_DISPLAY

        break;
    case FW_Const::GunMode_Calibration:
        #ifdef USES_DISPLAY
            OLED.ScreenModeChange(ExtDisplay::Screen_Calibrating);
            OLED.TopPanelUpdate("Cali: ", OF_Prefs::profiles[OF_Prefs::currentProfile].name);
        #endif // USES_DISPLAY
        break;
    case FW_Const::GunMode_Pause:
        stateFlags |= FW_Const::StateFlag_SavePreferencesEn | FW_Const::StateFlag_PrintSelectedProfile;
        pauseModeSelection = FW_Const::PauseMode_Calibrate;

        #ifdef USES_DISPLAY
          OLED.ScreenModeChange(ExtDisplay::Screen_Pause);
          OLED.TopPanelUpdate("Using ", OF_Prefs::profiles[OF_Prefs::currentProfile].name);

          if(OF_Prefs::toggles[OF_Const::simplePause]) 
              OLED.PauseListUpdate(pauseModeSelection);
          else OLED.PauseScreenShow(OF_Prefs::currentProfile, OF_Prefs::profiles[0].name, OF_Prefs::profiles[1].name, OF_Prefs::profiles[2].name, OF_Prefs::profiles[3].name);
        #endif // USES_DISPLAY

        break;
    case FW_Const::GunMode_Docked:
        stateFlags |= FW_Const::StateFlag_SavePreferencesEn;

        #ifdef USES_DISPLAY
            OLED.ScreenModeChange(ExtDisplay::Screen_Docked);
        #endif // USES_DISPLAY

        break;
    }

    #ifdef LED_ENABLE
        SetLedColorFromMode();
    #endif // LED_ENABLE
}

void FW_Common::SetRunMode(const FW_Const::RunMode_e &newMode)
{
    if(newMode >= FW_Const::RunMode_Count)
        return;

    // block Processing/test modes being applied to a profile
    if(newMode <= FW_Const::RunMode_ProfileMax && OF_Prefs::profiles[OF_Prefs::currentProfile].runMode != newMode) {
        OF_Prefs::profiles[OF_Prefs::currentProfile].runMode = newMode;
        stateFlags |= FW_Const::StateFlag_SavePreferencesEn;
    }
    
    if(runMode != newMode) {
        runMode = newMode;
    }
}

// An emitter whose brightest pixel stays below this value is reported as weak: the
// PAJ7025 detects a blob from brightness 130 (150 on the R2 at the highest
// sensitivity), so it is barely above that limit and can flicker in and out.
// Used by the WebApp IR view (sTestBlobs flag), in the same way for every camera: each
// driver provides the brightness on this scale (the DFRobot converts its intensity, see
// ReadDFRobotFull). In calibration a weak emitter only adds "weak signal" in the Apps: the
// target shot is accepted (see CaliIrProblems). Starting value: check it on the hardware
// with the IR test view (?irdebug in the WebApp address shows it).
constexpr uint8_t IR_WEAK_MAX_BRIGHTNESS = 170;

// Calibration IR view only: hysteresis around IR_WEAK_MAX_BRIGHTNESS, so that the "weak signal"
// line of the Apps does not flicker for an emitter at the limit (the colours of the crosshair
// and of the circles follow the brightness on a continuous scale and do not use the flag).
// A weak emitter becomes good from IR_WEAK_MAX_BRIGHTNESS + IR_WEAK_HYSTERESIS, a good one
// becomes weak below IR_WEAK_MAX_BRIGHTNESS - IR_WEAK_HYSTERESIS (190 and 150 with the values above).
constexpr uint8_t IR_WEAK_HYSTERESIS = 20;
static_assert(IR_WEAK_HYSTERESIS < IR_WEAK_MAX_BRIGHTNESS &&
              IR_WEAK_MAX_BRIGHTNESS + IR_WEAK_HYSTERESIS <= 255, "the hysteresis must stay within 0..255");

// Problem of the IR emitters for a calibration target shot (sCaliIrWarning bit).
constexpr uint8_t CALI_IR_MISSING = 0x01;   // the camera does not see all four emitters
constexpr uint8_t CALI_IR_ROLL = 0x02;      // the gun is rolled too far (CaliRollWithin)
constexpr uint8_t CALI_IR_AIM = 0x04;       // tolerant calibration: the gun is not aimed at the target
constexpr uint8_t CALI_IR_UNREFINED = 0x08; // tolerant calibration: not refined, it cannot be confirmed
constexpr uint8_t CALI_IR_STALE = 0x10;     // tolerant calibration: the tracker did not update the position in this frame
// OLED: how long the reason of a refused shot stays in the header, as in the WebApp window.
constexpr uint32_t CALI_WARNING_MS = 4000;

// Checks the last camera frame: all four emitters seen. A weak emitter does not refuse the
// shot. With the Extended format, an emitter seen but still without Extended data (the first
// Full read after the format switch failed) counts as missing.
static uint8_t CaliIrProblems()
{
    const unsigned int seenFlags = OpenFIRECamera::Seen();

    if((seenFlags & 0x0FU) != 0x0FU)
        return CALI_IR_MISSING;

    if(OpenFIRECamera::DataFormat() == OpenFIRECamera::DataFormat_Extended) {
        for(uint8_t i = 0; i < 4; ++i) {
            if(!OpenFIRECamera::Object(i).valid)
                return CALI_IR_MISSING;
        }
    }

    return 0;
}

#ifdef OPENFIRE_CALIBRATION_REFINEMENT
// Tolerant calibration (WebApp option, caliFlagTolerant): checks of a target shot. The two centre
// shots keep all four emitters (CaliIrProblems, with or without the IR view) and the roll limit.
// An edge needs two emitters seen, a corner none; with two or more emitters the tracker must have
// updated the position in this frame (a corner without it is skipped, like one with fewer
// than two emitters), the roll (tracker geometry) stays within the limit, and the
// shot must be at least half way from the centre towards its target on each axis of the target,
// so that a shot fired before reaching the target is refused (CALI_IR_AIM).
static uint8_t CaliTolerantShotProblems(uint8_t calStage, uint8_t corner)
{
    const bool cornerShot = corner < 4;
    if(!cornerShot && (calStage == FW_Const::Cali_Init || calStage == FW_Const::Cali_Center))
        return uint8_t(CaliIrProblems() | (CaliRollWithin(.5f) ? 0 : CALI_IR_ROLL));

    // Direction of the target: edges Top, Bottom, Left, Right; corners as cornerX/cornerY of ExecCalMode.
    static constexpr int8_t edgeX[4] = {0, 0, -1, 1}, edgeY[4] = {-1, 1, 0, 0};
    static constexpr int8_t cornerX[4] = {1, 1, -1, -1}, cornerY[4] = {-1, 1, 1, -1};
    if(!cornerShot && (calStage < FW_Const::Cali_Top || calStage > FW_Const::Cali_Right))
        return CALI_IR_MISSING;   // not a target shot of the tolerant sequence
    const int8_t dirX = cornerShot ? cornerX[corner] : edgeX[calStage - FW_Const::Cali_Top];
    const int8_t dirY = cornerShot ? cornerY[corner] : edgeY[calStage - FW_Const::Cali_Top];

    const unsigned int seen = OpenFIRECamera::Seen() & 0x0FU;
    const uint8_t seenCount = (seen & 1) + ((seen >> 1) & 1) + ((seen >> 2) & 1) + ((seen >> 3) & 1);
    if(seenCount < 2)
        return cornerShot ? 0 : CALI_IR_MISSING;
    const bool diamond = OF_Prefs::profiles[OF_Prefs::currentProfile].irLayout;
    if(!(diamond ? FW_Common::OpenFIREdiamond.updatedThisFrame() : FW_Common::OpenFIREsquare.updatedThisFrame()))
        // A corner without a new position cannot be measured in this frame (CaptureCalibrationFrame
        // drops it) and is skipped: after a dark moment the trackers need three emitters to start
        // again, so with two a refusal would never end.
        return cornerShot ? 0 : CALI_IR_STALE;

    uint8_t problems = CaliTrackerRollWithin(.5f) ? 0 : CALI_IR_ROLL;
    const float x = (FW_Common::mouseX - res_x / 2.0f) / (res_x / 2.0f);
    const float y = (FW_Common::mouseY - res_y / 2.0f) / (res_y / 2.0f);
    if(!((dirX == 0 || x * dirX >= .5f) && (dirY == 0 || y * dirY >= .5f)))
        problems |= CALI_IR_AIM;
    return problems;
}
#else
static uint8_t CaliTolerantShotProblems(uint8_t, uint8_t) { return 0; }
#endif

// Calibration IR view: weak flag last sent for each vertex (SendTestBlobs), for
// IR_WEAK_HYSTERESIS. None (plain limit for the next flag) when the vertex is not seen,
// outside the calibration and at the start of every calibration (ExecCalMode), so the
// hysteresis never carries over from an emitter that was lost or from a previous calibration.
enum TestBlobState_e : uint8_t {
    TestBlobState_None = 0,
    TestBlobState_Good,
    TestBlobState_Weak
};
static TestBlobState_e testBlobState[4] = {TestBlobState_None, TestBlobState_None,
                                           TestBlobState_None, TestBlobState_None};

// Standalone calibration only. Set to 0 for the original stationary cursor.
// Solo calibrazione dalla lightgun. Impostare 0 per il cursore fermo originale.
#ifndef CALI_CURSOR_ORBIT_ENABLED
#define CALI_CURSOR_ORBIT_ENABLED 1
#endif

#if CALI_CURSOR_ORBIT_ENABLED
constexpr uint16_t CALI_CURSOR_RADIUS_PX = 10;       // px in the 1920x1080 reference space
constexpr float CALI_CURSOR_REV_PER_SEC = 3.0f;    // revolutions per second / giri al secondo
constexpr uint32_t CALI_CURSOR_UPDATE_US = 10000;  // at most 100 reports/s; no extra delay

constexpr int32_t CALI_CURSOR_HID_MAX = 32767;
constexpr int32_t CALI_CURSOR_SCREEN_X = res_x >> 2;
constexpr int32_t CALI_CURSOR_SCREEN_Y = res_y >> 2;
static_assert(CALI_CURSOR_RADIUS_PX > 0 &&
              2U * CALI_CURSOR_RADIUS_PX < CALI_CURSOR_SCREEN_X &&
              2U * CALI_CURSOR_RADIUS_PX < CALI_CURSOR_SCREEN_Y, "cursor radius must fit inside the screen");
static_assert(CALI_CURSOR_REV_PER_SEC > 0.0f && CALI_CURSOR_REV_PER_SEC <= 10.0f,
              "cursor speed must be greater than 0 and at most 10 revolutions/s");
constexpr uint32_t CALI_CURSOR_TURN_US = (uint32_t)(1000000.0f / CALI_CURSOR_REV_PER_SEC + 0.5f);
static_assert(CALI_CURSOR_TURN_US <= std::numeric_limits<uint32_t>::max() / 32U,
              "cursor speed too low for 32-bit phase arithmetic");
constexpr int32_t CALI_CURSOR_RADIUS_X =
    (CALI_CURSOR_RADIUS_PX * CALI_CURSOR_HID_MAX + (CALI_CURSOR_SCREEN_X - 1) / 2) / (CALI_CURSOR_SCREEN_X - 1);
constexpr int32_t CALI_CURSOR_RADIUS_Y =
    (CALI_CURSOR_RADIUS_PX * CALI_CURSOR_HID_MAX + (CALI_CURSOR_SCREEN_Y - 1) / 2) / (CALI_CURSOR_SCREEN_Y - 1);

// 32 positions per turn from an 18-byte quarter-wave table. No runtime trigonometry.
static int16_t CaliCursorSin(uint8_t phase)
{
    static constexpr int16_t quarter[9] = {0, 6393, 12539, 18204, 23170, 27245, 30273, 32137, 32767};
    const uint8_t offset = phase & 7U;
    const int16_t value = quarter[(phase & 8U) ? 8U - offset : offset];
    return (phase & 16U) ? -value : value;
}

static void CaliCursorPosition(int32_t targetX, int32_t targetY, uint32_t phaseUs,
                               int32_t &cursorX, int32_t &cursorY)
{
    uint8_t phase = (uint8_t)(phaseUs * 32U / CALI_CURSOR_TURN_US);
    // At the edges start at the tangent point: the target stays on the actual edge,
    // not at the circle centre. Only the visual circle is shifted inside the screen.
    if(targetY == 0) phase += 24U;
    else if(targetY == CALI_CURSOR_HID_MAX) phase += 8U;
    else if(targetX == 0) phase += 16U;
    const int32_t centreX = targetX == 0 ? CALI_CURSOR_RADIUS_X :
                           targetX == CALI_CURSOR_HID_MAX ? CALI_CURSOR_HID_MAX - CALI_CURSOR_RADIUS_X : targetX;
    const int32_t centreY = targetY == 0 ? CALI_CURSOR_RADIUS_Y :
                           targetY == CALI_CURSOR_HID_MAX ? CALI_CURSOR_HID_MAX - CALI_CURSOR_RADIUS_Y : targetY;
    cursorX = centreX + CALI_CURSOR_RADIUS_X * CaliCursorSin(phase + 8U) / 32767;
    cursorY = centreY + CALI_CURSOR_RADIUS_Y * CaliCursorSin(phase) / 32767;
}

extern Adafruit_USBD_HID usbHid;

static bool CaliCursorReport(int32_t cursorX, int32_t cursorY)
{
    if(!TinyUSBDevices.onBattery) {
        // Animation is optional: skip a busy USB endpoint instead of waiting.
        // sendReport can also refuse after ready(); do not change the last position then.
        if(!usbHid.ready()) return false;
        hid_abs_mouse_report_t report = AbsMouse5.absmouse5Report;
        report.x = (int16_t)cursorX;
        report.y = (int16_t)cursorY;
        if(!usbHid.sendReport(HID_RID_e::HID_RID_MOUSE, &report, sizeof(report))) return false;
        AbsMouse5.move((int16_t)cursorX, (int16_t)cursorY);
        TinyUSBDevices.newReport[TinyUSBDevices_::reportMouse] = false;
    } else {
        // Keep the existing radio/Bluetooth routing, including the dongle.
        AbsMouse5.move((int16_t)cursorX, (int16_t)cursorY);
        AbsMouse5.report();
    }
    return true;
}
#endif // CALI_CURSOR_ORBIT_ENABLED

void FW_Common::ExecCalMode(const bool &fromDesktop)
{
    buttons.ReportDisable();

    // Calibration IR view: every emitter starts again from the plain weak limit.
    for(uint8_t i = 0; i < 4; ++i)
        testBlobState[i] = TestBlobState_None;

    uint8_t calStage = 0;
    uint8_t corner = 4;     // corner target being shot, 4 = none (see Cali_Corner)
    bool communicationFailed = false;
    bool tolerantUnrefined = false;   // tolerant calibration whose refinement failed: no confirmation
    uint8_t caliPayload[5];

    // Queste sostituiscono i vecchi valori hardcoded (512 e 384) e 
    // garantiscono una calibrazione perfetta sia per la DFRobot (4:3) che per la PixArt (1:1).
    // Center of the unified Mouse coordinate space.
    const CameraProfile& cameraProfile = OpenFIRECamera::Profile();
    const int CENTER_X = cameraProfile.mouseResX / 2;
    const int CENTER_Y = cameraProfile.mouseResY / 2;

    #ifdef OPENFIRE_CALIBRATION_REFINEMENT
        CalibrationScope calibrationCapture(cameraProfile,
            OF_Prefs::profiles[OF_Prefs::currentProfile].irLayout, fromDesktop && caliTolerant && caliCorners);
        // Only the refinement uses the four corners: always without an App, with an App
        // only when it asks for them (caliFlagCorners). Older Apps keep six targets.
        const bool cornerTargets = calibrationSession && (!fromDesktop || caliCorners);
        // Tolerant calibration: only when the WebApp asks for it with the corners (caliFlagTolerant).
        const bool tolerantShots = calibrationTolerant && cornerTargets;
    #else
        const bool cornerTargets = false;
        const bool tolerantShots = false;
    #endif
    // Cursor targets of the corners, in the order of Cali_Corner.
    static constexpr int32_t cornerX[4] = {32767, 32767, 0, 0};
    static constexpr int32_t cornerY[4] = {0, 32767, 32767, 0};

    // hold values in a buffer till calibration is complete
    int topOffset;
    int bottomOffset;
    int leftOffset;
    int rightOffset;

    // backup current values in case the user cancels
    int _topOffset = OF_Prefs::profiles[OF_Prefs::currentProfile].topOffset;
    int _bottomOffset = OF_Prefs::profiles[OF_Prefs::currentProfile].bottomOffset;
    int _leftOffset = OF_Prefs::profiles[OF_Prefs::currentProfile].leftOffset;
    int _rightOffset = OF_Prefs::profiles[OF_Prefs::currentProfile].rightOffset;
    float _TLled = OF_Prefs::profiles[OF_Prefs::currentProfile].TLled;
    float _TRled = OF_Prefs::profiles[OF_Prefs::currentProfile].TRled;
    float _adjX = OF_Prefs::profiles[OF_Prefs::currentProfile].adjX;
    float _adjY = OF_Prefs::profiles[OF_Prefs::currentProfile].adjY;

    // set current values to factory defaults
    OF_Prefs::profiles[OF_Prefs::currentProfile].topOffset = 0;
    OF_Prefs::profiles[OF_Prefs::currentProfile].bottomOffset = 0;
    OF_Prefs::profiles[OF_Prefs::currentProfile].leftOffset = 0;
    OF_Prefs::profiles[OF_Prefs::currentProfile].rightOffset = 0;
    #ifdef OPENFIRE_CALIBRATION_REFINEMENT
        // The LED shape too: kept for a cancel, none while shooting (the refinement measures it).
        const OpenFIRECalibration::Shape _shape = ProfileShape(OF_Prefs::profiles[OF_Prefs::currentProfile]);
        SetProfileShape(OF_Prefs::profiles[OF_Prefs::currentProfile], {});
        // And the parallax distance reference: no parallax correction while shooting.
        const float _caliArea = OF_Prefs::profiles[OF_Prefs::currentProfile].caliArea;
        OF_Prefs::profiles[OF_Prefs::currentProfile].caliArea = 0;
    #endif

    // Force center mouse to center (Absolute HID range 0-32767)
    AbsMouse5.move(32768/2, 32768/2);
    AbsMouse5.report();

    // Initialize current mouse positions (local variables)
    int32_t mouseCurrentX = 32768 / 2;
    int32_t mouseCurrentY = 32768 / 2;

    // Initialize variables for incremental movement
    int32_t mouseTargetX = mouseCurrentX;
    int32_t mouseTargetY = mouseCurrentY;
    bool mouseMoving = false;
    #ifdef USES_DISPLAY
        uint32_t caliWarningStamp = 0;  // OLED: when the reason of the last refused shot was shown
        bool caliWarningShown = false;
    #endif // USES_DISPLAY
    #if CALI_CURSOR_ORBIT_ENABLED
        uint32_t cursorOrbitStamp = micros();
        uint32_t cursorOrbitPhaseUs = 0;
    #endif

    // Jack in, CaliMan, execute!!!
    SetMode(FW_Const::GunMode_Calibration);
    #ifdef USES_DISPLAY
        OLED.CalibrationStageUpdate(FW_Const::Cali_Init, cornerTargets);
    #endif // USES_DISPLAY
    if(fromDesktop) {
        const uint8_t stage = FW_Const::Cali_Init;
        if(!OF_Serial::AppSerialSendResponse(OF_Const::sCaliStageUpd, &stage, 1))
            goto calibration_failed;
    }

    while(gunMode == FW_Const::GunMode_Calibration) {
        buttons.Poll(1);

        if(fromDesktop)
            OF_Serial::SerialProcessingDocked();
        const bool desktopCancel = fromDesktop && OF_Serial::AppSerialTakeCalibrationCancel();

        if(irPosUpdateTick) {
            irPosUpdateTick = 0;
            #ifdef OPENFIRE_CALIBRATION_REFINEMENT
                const uint32_t beforeFrame = calibrationSession ? calibrationSession->frameCount() : 0;
            #endif
            GetPosition();
            #ifdef OPENFIRE_CALIBRATION_REFINEMENT
                // A failed/discarded camera read must not leave a usable old window.
                if(calibrationSession && calibrationSession->frameCount() == beforeFrame)
                    calibrationSession->invalidate();
            #endif
        }

        if(fromDesktop && camNotAvailable)
            goto calibration_failed;

        // Handle incremental mouse movement
        if (mouseMoving) {
            int32_t deltaX = mouseTargetX - mouseCurrentX;
            int32_t deltaY = mouseTargetY - mouseCurrentY;
            int32_t stepX = 30;
            int32_t stepY = 30;

            if (abs(deltaX) < stepX) stepX = abs(deltaX);
            if (abs(deltaY) < stepY) stepY = abs(deltaY);

            if (deltaX != 0)
                mouseCurrentX += (deltaX > 0) ? stepX : -stepX;

            if (deltaY != 0)
                mouseCurrentY += (deltaY > 0) ? stepY : -stepY;

            AbsMouse5.move(mouseCurrentX, mouseCurrentY);
            AbsMouse5.report();

            if (mouseCurrentX == mouseTargetX && mouseCurrentY == mouseTargetY) {
                mouseMoving = false;
                #if CALI_CURSOR_ORBIT_ENABLED
                    cursorOrbitStamp = micros();
                    cursorOrbitPhaseUs = 0;
                #endif
                delay(5);  // Optional small delay
            }
        }
        #if CALI_CURSOR_ORBIT_ENABLED
        else if(!fromDesktop && buttons.pressed != FW_Const::BtnMask_Trigger) {
            const uint32_t now = micros();
            const uint32_t elapsed = now - cursorOrbitStamp; // wrap-safe micros() difference
            if(elapsed >= CALI_CURSOR_UPDATE_US) {
                cursorOrbitStamp = now;
                cursorOrbitPhaseUs = (cursorOrbitPhaseUs + elapsed % CALI_CURSOR_TURN_US) % CALI_CURSOR_TURN_US;
                int32_t cursorX;
                int32_t cursorY;
                CaliCursorPosition(mouseTargetX, mouseTargetY, cursorOrbitPhaseUs, cursorX, cursorY);
                if((cursorX != mouseCurrentX || cursorY != mouseCurrentY) && CaliCursorReport(cursorX, cursorY)) {
                    // Travel to the next target starts at the last reported position.
                    // Camera mouseX/mouseY and the calibration targets are never modified.
                    mouseCurrentX = cursorX;
                    mouseCurrentY = cursorY;
                }
            }
        }
        #endif // CALI_CURSOR_ORBIT_ENABLED

        // From the gun alone and in the WebApp IR view: every target shot (centre, the four edges,
        // the corners when used, final centre) is refused while an emitter is missing, so that
        // each reading is taken with all four emitters seen (a weak one is accepted). An App
        // without the IR view keeps accepting it, as before.
        // With a narrow camera close to the screen an emitter can leave the field at the edges:
        // the player then steps back. The confirmation of the verify stage is not checked.
        // Every target shot is also refused, in every case, while the gun is rolled beyond half
        // the angle that would swap the emitters (CaliRollWithin).
        // The tolerant calibration has its own checks (CaliTolerantShotProblems).
        // The stage does not change; the Apps are told why (sCaliIrWarning), and the OLED shows
        // it in the header.
        const bool targetShot = buttons.pressed == FW_Const::BtnMask_Trigger && !mouseMoving &&
                                calStage <= FW_Const::Cali_Center;
        const uint8_t shotProblems = !targetShot ? 0 : tolerantShots ? CaliTolerantShotProblems(calStage, corner)
            : uint8_t(((!fromDesktop || caliIrView) ? CaliIrProblems() : 0) | (CaliRollWithin(.5f) ? 0 : CALI_IR_ROLL));
        // Tolerant calibration: a corner shot is never refused. With two or three emitters the
        // tracker can assign them to the wrong vertices until it sees all four again, and the
        // aim and roll checks then fail with a correct aim: such a corner is taken without
        // measuring it, so it neither blocks the calibration nor reaches the refinement.
        const bool cornerSkipped = tolerantShots && corner < 4 && shotProblems != 0;
        const uint8_t shotRefusal = cornerSkipped ? 0 : shotProblems;
        #ifdef USES_DISPLAY
            // The header goes back to the profile after CALI_WARNING_MS or at the next accepted shot.
            if(shotRefusal) {
                OLED.TopPanelUpdate("", (shotRefusal & CALI_IR_MISSING) ? "LED NOT SEEN" :
                                        (shotRefusal & CALI_IR_ROLL) ? "HOLD GUN UPRIGHT" :
                                        (shotRefusal & CALI_IR_STALE) ? "HOLD AIM STEADY" : "AIM AT TARGET");
                caliWarningStamp = millis();
                caliWarningShown = true;
            } else if(caliWarningShown && (targetShot || millis() - caliWarningStamp >= CALI_WARNING_MS)) {
                OLED.TopPanelUpdate("Cali: ", OF_Prefs::profiles[OF_Prefs::currentProfile].name);
                caliWarningShown = false;
            }
        #endif // USES_DISPLAY

        // Handle button presses and calibration stages
        if(((buttons.pressedReleased & (FW_Const::ExitPauseModeBtnMask | FW_Const::ExitPauseModeHoldBtnMask)) && !justBooted) ||
           desktopCancel) {
            goto calibration_cancelled;
        } else if(shotRefusal) {
            if(fromDesktop && !OF_Serial::AppSerialSendResponse(OF_Const::sCaliIrWarning, &shotRefusal, 1))
                goto calibration_failed;
        } else if(buttons.pressed == FW_Const::BtnMask_Trigger && !mouseMoving && corner < 4) {
            // A corner, between the right edge and the final centre: the stage stays Cali_Center
            // and the edge offsets are already set; only the refinement uses this shot.
            #ifdef OPENFIRE_CALIBRATION_REFINEMENT
                if(calibrationSession) {
                    if(cornerSkipped)   // a skipped corner stays invalid; the next target starts its own history
                        calibrationSession->invalidate();
                    else
                        calibrationSession->capture(FW_Const::Cali_Center + 1 + corner, micros());
                }
            #endif
            ++corner;
            const uint8_t stage = corner < 4 ? FW_Const::Cali_Corner + corner : FW_Const::Cali_Center;
            if(fromDesktop && !OF_Serial::AppSerialSendResponse(OF_Const::sCaliStageUpd, &stage, 1))
                goto calibration_failed;
            if(!fromDesktop) {
                mouseTargetX = corner < 4 ? cornerX[corner] : 32768 / 2;
                mouseTargetY = corner < 4 ? cornerY[corner] : 32768 / 2;
                mouseMoving = true;
            }
            #ifdef USES_DISPLAY
                OLED.CalibrationStageUpdate(stage, cornerTargets);
            #endif // USES_DISPLAY
        } else if(buttons.pressed == FW_Const::BtnMask_Trigger && !mouseMoving) {
            #ifdef OPENFIRE_CALIBRATION_REFINEMENT
                if(calibrationSession && calStage < 6)
                    calibrationSession->capture(calStage,micros());
            #endif
            ++calStage;
            // After the right edge the corners come first, when used, then the final centre.
            if(calStage == FW_Const::Cali_Center && cornerTargets) corner = 0;
            const uint8_t nextStage = corner < 4 ? FW_Const::Cali_Corner : calStage;
            if(fromDesktop && !OF_Serial::AppSerialSendResponse(OF_Const::sCaliStageUpd, &nextStage, 1))
                goto calibration_failed;

            switch(calStage) {
                case FW_Const::Cali_Init:
                    // Initial state, nothing to do (but center cursor for desktop use)
                    if(fromDesktop) {
                        AbsMouse5.move(32768/2, 32768/2);
                        AbsMouse5.report();
                    }
                    break;
                case FW_Const::Cali_Top:
                    if(!OF_Prefs::profiles[OF_Prefs::currentProfile].irLayout &&
                       (!(OpenFIREsquare.H() > 0) || !std::isfinite(OpenFIREsquare.H()) ||
                        !(OpenFIREsquare.W() > 0) || !std::isfinite(OpenFIREsquare.W())))
                        goto calibration_failed;
                    // Reset Offsets
                    topOffset = 0;
                    bottomOffset = 0;
                    leftOffset = 0;
                    rightOffset = 0;

                    // Set Cam center offsets using dynamic CENTER_X and CENTER_Y
                    if(OF_Prefs::profiles[OF_Prefs::currentProfile].irLayout) {
                        OF_Prefs::profiles[OF_Prefs::currentProfile].adjX = (OpenFIREdiamond.testMedianX() - CENTER_X) * cos(OpenFIREdiamond.Ang()) -
                                                                             (OpenFIREdiamond.testMedianY() - CENTER_Y) * sin(OpenFIREdiamond.Ang()) + CENTER_X;
                        OF_Prefs::profiles[OF_Prefs::currentProfile].adjY = (OpenFIREdiamond.testMedianX() - CENTER_X) * sin(OpenFIREdiamond.Ang()) +
                                                                             (OpenFIREdiamond.testMedianY() - CENTER_Y) * cos(OpenFIREdiamond.Ang()) + CENTER_Y;
                    } else {
                        OF_Prefs::profiles[OF_Prefs::currentProfile].adjX = (OpenFIREsquare.testMedianX() - CENTER_X) * cos(OpenFIREsquare.Ang()) -
                                                                             (OpenFIREsquare.testMedianY() - CENTER_Y) * sin(OpenFIREsquare.Ang()) + CENTER_X;
                        OF_Prefs::profiles[OF_Prefs::currentProfile].adjY = (OpenFIREsquare.testMedianX() - CENTER_X) * sin(OpenFIREsquare.Ang()) +
                                                                             (OpenFIREsquare.testMedianY() - CENTER_Y) * cos(OpenFIREsquare.Ang()) + CENTER_Y;
                        // Work out LED locations by assuming height is 100%
                        OF_Prefs::profiles[OF_Prefs::currentProfile].TLled = (res_x / 2) - ((OpenFIREsquare.W() * (res_y  / OpenFIREsquare.H())) / 2);
                        OF_Prefs::profiles[OF_Prefs::currentProfile].TRled = (res_x / 2) + ((OpenFIREsquare.W() * (res_y  / OpenFIREsquare.H())) / 2);
                    }

                    // Update Cam centre in perspective library
                    OpenFIREper.source(OF_Prefs::profiles[OF_Prefs::currentProfile].adjX, OF_Prefs::profiles[OF_Prefs::currentProfile].adjY);
                    OpenFIREper.deinit(0);

                    // Set mouse movement to top position
                    if(!fromDesktop) {
                        mouseTargetX = 32768 / 2;
                        mouseTargetY = 0;
                        mouseMoving = true;
                    }
                    break;
                case FW_Const::Cali_Bottom:
                    // Set Offset buffer
                    topOffset = mouseY;

                    caliPayload[0] = 1;
                    memcpy(&caliPayload[1], &topOffset, sizeof(int));
                    if(fromDesktop && !OF_Serial::AppSerialSendResponse(OF_Const::sCaliInfoUpd, caliPayload, sizeof(caliPayload)))
                        goto calibration_failed;

                    // Set mouse movement to bottom position
                    if(!fromDesktop) {
                        mouseTargetX = 32768 / 2;
                        mouseTargetY = 32767;
                        mouseMoving = true;
                    }
                    break;
                case FW_Const::Cali_Left:
                    // Set Offset buffer
                    bottomOffset = (res_y - mouseY);

                    caliPayload[0] = 2;
                    memcpy(&caliPayload[1], &bottomOffset, sizeof(int));
                    if(fromDesktop && !OF_Serial::AppSerialSendResponse(OF_Const::sCaliInfoUpd, caliPayload, sizeof(caliPayload)))
                        goto calibration_failed;

                    // Set mouse movement to left position
                    if(!fromDesktop) {
                        mouseTargetX = 0;
                        mouseTargetY = 32768 / 2;
                        mouseMoving = true;
                    }
                    break;
                case FW_Const::Cali_Right:
                    // Set Offset buffer
                    leftOffset = mouseX;

                    caliPayload[0] = 3;
                    memcpy(&caliPayload[1], &leftOffset, sizeof(int));
                    if(fromDesktop && !OF_Serial::AppSerialSendResponse(OF_Const::sCaliInfoUpd, caliPayload, sizeof(caliPayload)))
                        goto calibration_failed;

                    // Set mouse movement to right position
                    if(!fromDesktop) {
                        mouseTargetX = 32767;
                        mouseTargetY = 32768 / 2;
                        mouseMoving = true;
                    }
                    break;
                case FW_Const::Cali_Center:
                    // Set Offset buffer
                    rightOffset = (res_x - mouseX);

                    caliPayload[0] = 4;
                    memcpy(&caliPayload[1], &rightOffset, sizeof(int));
                    if(fromDesktop && !OF_Serial::AppSerialSendResponse(OF_Const::sCaliInfoUpd, caliPayload, sizeof(caliPayload)))
                        goto calibration_failed;

                    // Save Offset buffer to profile
                    OF_Prefs::profiles[OF_Prefs::currentProfile].topOffset = topOffset;
                    OF_Prefs::profiles[OF_Prefs::currentProfile].bottomOffset = bottomOffset;
                    OF_Prefs::profiles[OF_Prefs::currentProfile].leftOffset = leftOffset;
                    OF_Prefs::profiles[OF_Prefs::currentProfile].rightOffset = rightOffset;

                    // Move to the first corner, or back to center calibration point
                    if(!fromDesktop) {
                        mouseTargetX = corner < 4 ? cornerX[0] : 32768 / 2;
                        mouseTargetY = corner < 4 ? cornerY[0] : 32768 / 2;
                        mouseMoving = true;
                    }
                    break;
                case FW_Const::Cali_Verify:
                    // Apply new Cam center offsets with Offsets applied using dynamic CENTER_X and CENTER_Y
                    if(OF_Prefs::profiles[OF_Prefs::currentProfile].irLayout) {
                        OF_Prefs::profiles[OF_Prefs::currentProfile].adjX = (OpenFIREdiamond.testMedianX() - CENTER_X) * cos(OpenFIREdiamond.Ang()) -
                                                                             (OpenFIREdiamond.testMedianY() - CENTER_Y) * sin(OpenFIREdiamond.Ang()) + CENTER_X;
                        OF_Prefs::profiles[OF_Prefs::currentProfile].adjY = (OpenFIREdiamond.testMedianX() - CENTER_X) * sin(OpenFIREdiamond.Ang()) +
                                                                             (OpenFIREdiamond.testMedianY() - CENTER_Y) * cos(OpenFIREdiamond.Ang()) + CENTER_Y;
                    } else {
                        OF_Prefs::profiles[OF_Prefs::currentProfile].adjX = (OpenFIREsquare.testMedianX() - CENTER_X) * cos(OpenFIREsquare.Ang()) -
                                                                             (OpenFIREsquare.testMedianY() - CENTER_Y) * sin(OpenFIREsquare.Ang()) + CENTER_X;
                        OF_Prefs::profiles[OF_Prefs::currentProfile].adjY = (OpenFIREsquare.testMedianX() - CENTER_X) * sin(OpenFIREsquare.Ang()) +
                                                                             (OpenFIREsquare.testMedianY() - CENTER_Y) * cos(OpenFIREsquare.Ang()) + CENTER_Y;
                    }

                    #ifdef OPENFIRE_CALIBRATION_REFINEMENT
                        if(calibrationSession) {
                            auto& profile = OF_Prefs::profiles[OF_Prefs::currentProfile];
                            OpenFIRECalibration::Parameters original, refined;
                            original.sourceX = profile.adjX; original.sourceY = profile.adjY;
                            original.ledLeft = profile.TLled; original.ledRight = profile.TRled;
                            original.offsets[0] = profile.topOffset;
                            original.offsets[1] = profile.bottomOffset;
                            original.offsets[2] = profile.leftOffset;
                            original.offsets[3] = profile.rightOffset;
                            if(calibrationSession->refine(original,refined)) {
                                profile.adjX = refined.sourceX; profile.adjY = refined.sourceY;
                                profile.TLled = refined.ledLeft; profile.TRled = refined.ledRight;
                                profile.topOffset = refined.offsets[0];
                                profile.bottomOffset = refined.offsets[1];
                                profile.leftOffset = refined.offsets[2];
                                profile.rightOffset = refined.offsets[3];
                                SetProfileShape(profile, refined.shape);
                                // Replace the App's provisional edge values with the
                                // final ones using the existing protocol messages.
                                for(uint8_t i = 0; i < 4; ++i) {
                                    caliPayload[0] = i+1;
                                    memcpy(&caliPayload[1],&refined.offsets[i],sizeof(int32_t));
                                    if(fromDesktop && !OF_Serial::AppSerialSendResponse(
                                            OF_Const::sCaliInfoUpd,caliPayload,sizeof(caliPayload)))
                                        goto calibration_failed;
                                }
                            } else if(tolerantShots) {
                                // Tolerant: the edge values alone may come from rebuilt emitters.
                                tolerantUnrefined = true;
                            }
                        }
                    #endif

                    caliPayload[0] = 5;
                    memcpy(&caliPayload[1], &OF_Prefs::profiles[OF_Prefs::currentProfile].TLled, sizeof(float));
                    if(fromDesktop && !OF_Serial::AppSerialSendResponse(OF_Const::sCaliInfoUpd, caliPayload, sizeof(caliPayload)))
                        goto calibration_failed;

                    caliPayload[0] = 6;
                    memcpy(&caliPayload[1], &OF_Prefs::profiles[OF_Prefs::currentProfile].TRled, sizeof(float));
                    if(fromDesktop && !OF_Serial::AppSerialSendResponse(OF_Const::sCaliInfoUpd, caliPayload, sizeof(caliPayload)))
                        goto calibration_failed;

                    #ifdef OPENFIRE_CALIBRATION_REFINEMENT
                        // Parallax distance reference: LED area while aiming at the final centre.
                        OF_Prefs::profiles[OF_Prefs::currentProfile].caliArea = OpenFIREper.area();
                    #endif

                    // Update Cam centre in perspective library
                    OpenFIREper.source(OF_Prefs::profiles[OF_Prefs::currentProfile].adjX, OF_Prefs::profiles[OF_Prefs::currentProfile].adjY);
                    OpenFIREper.deinit(0);

                    // Let the user test.
                    SetMode(FW_Const::GunMode_Verification);
                    #ifdef USES_DISPLAY
                        OLED.CalibrationStageUpdate(FW_Const::Cali_Verify);
                    #endif // USES_DISPLAY
                    // Tolerant calibration not refined: the App asks to repeat it (A/B), the
                    // trigger does not confirm it.
                    if(tolerantUnrefined && fromDesktop &&
                       !OF_Serial::AppSerialSendResponse(OF_Const::sCaliIrWarning, &CALI_IR_UNREFINED, 1))
                        goto calibration_failed;
                    while(gunMode == FW_Const::GunMode_Verification) {
                        buttons.Poll();

                        if(fromDesktop)
                            OF_Serial::SerialProcessingDocked();
                        const bool verificationCancel = fromDesktop && OF_Serial::AppSerialTakeCalibrationCancel();

                        if(irPosUpdateTick) {
                            irPosUpdateTick = 0;
                            GetPosition();
                        }

                        if(fromDesktop && camNotAvailable)
                            goto calibration_failed;

                        // Cancellation wins over a simultaneous trigger/restart.
                        if(verificationCancel ||
                           ((buttons.pressedReleased & FW_Const::ExitPauseModeBtnMask) && !justBooted))
                            goto calibration_cancelled;

                        // If it's good, move onto calibration finish.
                        if(buttons.pressed == FW_Const::BtnMask_Trigger && tolerantUnrefined) {
                            if(fromDesktop && !OF_Serial::AppSerialSendResponse(OF_Const::sCaliIrWarning, &CALI_IR_UNREFINED, 1))
                                goto calibration_failed;
                        } else if(buttons.pressed == FW_Const::BtnMask_Trigger) {
                            calStage++;
                            // Stay in Verification Mode; the code outside of the calibration loop will catch us.
                            break;
                        // Press A/B to restart calibration for current profile
                        } else if(buttons.pressedReleased & FW_Const::ExitPauseModeHoldBtnMask) {
                            calStage = 0;
                            tolerantUnrefined = false;
                            #ifdef OPENFIRE_CALIBRATION_REFINEMENT
                                if(calibrationSession) calibrationSession->reset();
                                SetProfileShape(OF_Prefs::profiles[OF_Prefs::currentProfile], {});
                                OF_Prefs::profiles[OF_Prefs::currentProfile].caliArea = 0;
                            #endif
                            const uint8_t stage = FW_Const::Cali_Init;
                            if(fromDesktop && !OF_Serial::AppSerialSendResponse(OF_Const::sCaliStageUpd, &stage, 1))
                                goto calibration_failed;

                            // (Re)set current values to factory defaults
                            OF_Prefs::profiles[OF_Prefs::currentProfile].topOffset = 0;
                            OF_Prefs::profiles[OF_Prefs::currentProfile].bottomOffset = 0;
                            OF_Prefs::profiles[OF_Prefs::currentProfile].leftOffset = 0;
                            OF_Prefs::profiles[OF_Prefs::currentProfile].rightOffset = 0;
                            
                            // RESET DEL CENTRO OTTICO USANDO I VALORI DINAMICI
                            OF_Prefs::profiles[OF_Prefs::currentProfile].adjX = CENTER_X;
                            OF_Prefs::profiles[OF_Prefs::currentProfile].adjY = CENTER_Y;
                            
                            SetMode(FW_Const::GunMode_Calibration);
                            AbsMouse5.move(32768/2, 32768/2);
                            AbsMouse5.report();
                            #if CALI_CURSOR_ORBIT_ENABLED
                                if(!fromDesktop) {
                                    mouseCurrentX = mouseTargetX = 32768 / 2;
                                    mouseCurrentY = mouseTargetY = 32768 / 2;
                                    mouseMoving = false;
                                    cursorOrbitStamp = micros();
                                    cursorOrbitPhaseUs = 0;
                                }
                            #endif

                        }
                    }
                    break;
                default:
                    break;
            }
            #ifdef USES_DISPLAY
                // Show the next target after capturing this shot, including a restart.
                if(gunMode == FW_Const::GunMode_Calibration)
                    OLED.CalibrationStageUpdate(corner < 4 ? FW_Const::Cali_Corner : calStage, cornerTargets);
            #endif // USES_DISPLAY
        }
    }

    // Break calibration
    if(justBooted) {
        // If this is an initial calibration, save it immediately!
        stateFlags |= FW_Const::StateFlag_SavePreferencesEn;
        SavePreferences();
        if(fromDesktop)
            SetMode(FW_Const::GunMode_Docked);
        else {
            // After confirming the first standalone calibration, return to Run.
            SetMode(FW_Const::GunMode_Run);
        }
    } else if(fromDesktop) {
        SetMode(FW_Const::GunMode_Docked);
    } else SetMode(FW_Const::GunMode_Run);

    #ifdef USES_RUMBLE
        if(OF_Prefs::toggles[OF_Const::rumble]) {
            analogWrite(OF_Prefs::pins[OF_Const::rumblePin], OF_Prefs::settings[OF_Const::rumbleStrength]);
            delay(80);
            #ifdef ARDUINO_ARCH_ESP32
                analogWrite(OF_Prefs::pins[OF_Const::rumblePin], 0);  // [ESP32_PORT] per EPS32
            #else // rp2040
            digitalWrite(OF_Prefs::pins[OF_Const::rumblePin], LOW);
            #endif
            delay(50);
            analogWrite(OF_Prefs::pins[OF_Const::rumblePin], OF_Prefs::settings[OF_Const::rumbleStrength]);
            delay(125);
            #ifdef ARDUINO_ARCH_ESP32
                analogWrite(OF_Prefs::pins[OF_Const::rumblePin], 0);  // [ESP32_PORT] per ESP32
            #else // rp2040            
            digitalWrite(OF_Prefs::pins[OF_Const::rumblePin], LOW);
            #endif
        }
    #endif // USES_RUMBLE

    // The trigger has confirmed the new calibration. A lost final ACK must
    // not undo values that the App may already have accepted.
    calStage = FW_Const::Cali_Verify + 1;
    if(fromDesktop && !OF_Serial::AppSerialSendResponse(OF_Const::sCaliStageUpd, &calStage, 1))
        OF_Serial::AppSerialSendError();
    return;

calibration_failed:
    communicationFailed = true;

calibration_cancelled:
    // One restore path for user cancellation and failed intermediate updates.
    OF_Prefs::profiles[OF_Prefs::currentProfile].topOffset = _topOffset;
    OF_Prefs::profiles[OF_Prefs::currentProfile].bottomOffset = _bottomOffset;
    OF_Prefs::profiles[OF_Prefs::currentProfile].leftOffset = _leftOffset;
    OF_Prefs::profiles[OF_Prefs::currentProfile].rightOffset = _rightOffset;
    OF_Prefs::profiles[OF_Prefs::currentProfile].TLled = _TLled;
    OF_Prefs::profiles[OF_Prefs::currentProfile].TRled = _TRled;
    OF_Prefs::profiles[OF_Prefs::currentProfile].adjX = _adjX;
    OF_Prefs::profiles[OF_Prefs::currentProfile].adjY = _adjY;
    #ifdef OPENFIRE_CALIBRATION_REFINEMENT
        SetProfileShape(OF_Prefs::profiles[OF_Prefs::currentProfile], _shape);
        OF_Prefs::profiles[OF_Prefs::currentProfile].caliArea = _caliArea;
    #endif
    OpenFIREper.source(_adjX, _adjY);
    OpenFIREper.deinit(0);
    stateFlags |= FW_Const::StateFlag_PrintSelectedProfile;

    SetMode(fromDesktop ? FW_Const::GunMode_Docked : FW_Const::GunMode_Run);

    if(fromDesktop) {
        if(!communicationFailed) {
            // Reuse existing messages: reset the App's provisional values
            // before End, so it cannot report a cancelled calibration as saved.
            calStage = FW_Const::Cali_Init;
            if(!OF_Serial::AppSerialSendResponse(OF_Const::sCaliStageUpd, &calStage, 1))
                communicationFailed = true;
            else {
                calStage = FW_Const::Cali_Verify + 1;
                if(!OF_Serial::AppSerialSendResponse(OF_Const::sCaliStageUpd, &calStage, 1))
                    communicationFailed = true;
            }
        }

        if(communicationFailed)
            OF_Serial::AppSerialSendError();
    }
}

// IR test view and calibration IR view (sTestBlobs): area and brightness of the camera blob
// drawn at each vertex. Called in RunMode_Processing and with caliIrView, where GetPosition()
// keeps the camera in Extended format, right before sTestCoords (which
// makes the App redraw). Apps that do not know sTestBlobs ignore it.
//
// The trackers do not expose which camera object became which vertex, so
// every valid blob is mapped into the same test space as sTestCoords (the
// transform of the tracker's begin() followed by the sTestCoords mapping)
// and paired with the nearest vertex: pairs are taken shortest first and
// each blob and vertex is used once. A vertex estimated by the tracker (LED
// not seen) stays unpaired, since every real blob is nearer to its own
// vertex; a pair longer than half the shortest vertex distance is rejected.
//
// Payload (21 bytes): [0] format version (1), then for each vertex, in the
// sTestCoords order: flags (bit 0 = seen by the camera, bit 1 = weak, see
// IR_WEAK_MAX_BRIGHTNESS, with IR_WEAK_HYSTERESIS in the calibration IR view; Apps that do
// not know bit 1 ignore it), average brightness,
// max brightness, area (uint16, little endian; 0 when not seen).
//
// The pairing distances are computed in 32 bits. Coordinates are limited to
// +-TEST_PAIR_COORD_LIMIT first: the largest squared distance is then
// 2 * (2 * 16383)^2 = 2147221912, below INT32_MAX (2147483647). The limit is
// not tuned: it is the largest value that keeps that sum within int32_t.
// Blobs are always inside the test view (0 .. res_x >> 2 = 1920), so only a
// vertex estimated more than about 8 view widths outside the view is moved,
// and such a vertex is never near enough to a blob to be paired anyway.
constexpr int32_t TEST_PAIR_COORD_LIMIT = 16383;
static_assert(2 * TEST_PAIR_COORD_LIMIT <= 32767, "2 * (2 * limit)^2 must fit in int32_t");
static_assert((res_x >> 2) <= TEST_PAIR_COORD_LIMIT, "the IR test view must be inside the pairing limit");

static inline int32_t ClampTestCoord(int32_t value)
{
    if(value > TEST_PAIR_COORD_LIMIT)
        return TEST_PAIR_COORD_LIMIT;
    if(value < -TEST_PAIR_COORD_LIMIT)
        return -TEST_PAIR_COORD_LIMIT;
    return value;
}

// WebApp lens refinement (sIRTest with irTestFlagLens). The WebApp fits the lens values from
// these vertices: the firmware only reports what the tracker sees, it does not know the camera.
//
// sLensSample payload (34 bytes): [0] format version (1), [1] flags (bit 0 = Diamond layout,
// bit 1 = complete: the four vertices measured in this camera read, see LensMeasuredVertices),
// then the four tracker vertices x0, y0 .. x3, y3 as int32 little endian, in the tracker's
// internal camera coordinates (Profile().mouseResX/Y), before lens correction and filtering
// when complete (otherwise the tracker's output, only to draw). Order: Square TL, TR, BL, BR;
// Diamond top, right, bottom, left.
void FW_Common::SendLensSample(const int32_t (&vertexX)[4], const int32_t (&vertexY)[4],
                               bool diamond, bool complete)
{
    constexpr uint8_t LENS_SAMPLE_VERSION = 1;
    uint8_t payload[2 + 8 * sizeof(int32_t)];
    payload[0] = LENS_SAMPLE_VERSION;
    payload[1] = (diamond ? 0x01 : 0x00) | (complete ? 0x02 : 0x00);
    for(int i = 0; i < 4; ++i) {
        memcpy(&payload[2 + i * 8], &vertexX[i], sizeof(int32_t));
        memcpy(&payload[6 + i * 8], &vertexY[i], sizeof(int32_t));
    }
    OF_Serial::AppSerialSendEvent(OF_Const::sLensSample, payload, sizeof(payload));
}

// sLensInfo payload (49 bytes), sent once when the lens refinement starts: [0] format version (1),
// mouseResX, mouseResY (int32 LE: the space of sLensSample), then two groups of five float32 LE
// K1, K2, lensCorrectionMax, lensCorrectionMin, lensFocalRatio: first the camera record
// (the defaults), then the values in use (record + refined values saved in settings).
void FW_Common::SendLensInfo()
{
    constexpr uint8_t LENS_INFO_VERSION = 1;
    const CameraProfile& record = OpenFIRECamera::RecordProfile();
    const CameraProfile& active = OpenFIRECamera::Profile();
    uint8_t payload[1 + 2 * sizeof(int32_t) + 10 * sizeof(float)];
    payload[0] = LENS_INFO_VERSION;
    const int32_t res[2] = { active.mouseResX, active.mouseResY };
    memcpy(&payload[1], res, sizeof(res));
    const CameraProfile* group[2] = { &record, &active };
    for(int g = 0; g < 2; ++g) {
        const float values[5] = { group[g]->lensRadialK1, group[g]->lensRadialK2,
                                  group[g]->lensCorrectionMax, group[g]->lensCorrectionMin,
                                  group[g]->lensFocalRatio };
        memcpy(&payload[9 + g * sizeof(values)], values, sizeof(values));
    }
    OF_Serial::AppSerialSendEvent(OF_Const::sLensInfo, payload, sizeof(payload));
}

static void SendTestBlobs(const int32_t (&vertexXin)[4], const int32_t (&vertexYin)[4],
                          bool diamond, const CameraProfile& profile)
{
    constexpr uint8_t TEST_BLOBS_VERSION = 1;
    constexpr uint8_t TEST_BLOB_SEEN = 0x01;
    constexpr uint8_t TEST_BLOB_WEAK = 0x02;
    // EN: Same in all four entries: the tracker computed a new position in this frame (WebApp aim
    //     test: after a dark moment the trackers keep the old one until three emitters are seen).
    //     Not set with the classic trackers. The IR test views read only bits 0-1.
    // IT: Uguale nelle quattro voci: il tracker ha calcolato una nuova posizione in questo frame
    //     (prova puntamento WebApp: dopo il buio i tracker tengono la vecchia finche' non vedono
    //     tre emettitori). Non impostato con i tracker classici. Le viste del test IR leggono solo i bit 0-1.
    constexpr uint8_t TEST_BLOB_TRACKED = 0x04;
    uint8_t tracked = 0;
    #ifdef USE_DIAMOND_ADVANCED
        if(diamond && FW_Common::OpenFIREdiamond.updatedThisFrame()) tracked = TEST_BLOB_TRACKED;
    #endif // USE_DIAMOND_ADVANCED
    #ifdef USE_SQUARE_ADVANCED
        if(!diamond && FW_Common::OpenFIREsquare.updatedThisFrame()) tracked = TEST_BLOB_TRACKED;
    #endif // USE_SQUARE_ADVANCED
    constexpr int32_t MIN_PAIR_DISTANCE = 20; // test-space px, lower bound of the pairing limit

    int32_t vertexX[4];
    int32_t vertexY[4];
    for(uint8_t i = 0; i < 4; ++i) {
        vertexX[i] = ClampTestCoord(vertexXin[i]);
        vertexY[i] = ClampTestCoord(vertexYin[i]);
    }

    const unsigned int seenFlags = OpenFIRECamera::Seen();
    const int camMaxY = (profile.mouseResY - 1) >> profile.camToMouseShift;

    int32_t blobX[4];
    int32_t blobY[4];
    bool blobValid[4];

    for(uint8_t j = 0; j < 4; ++j) {
        const OpenFIRECamera::ObjectData& object = OpenFIRECamera::Object(j);

        // Same validity limits as Square Advanced (also keeps the shifts non-negative).
        blobValid[j] = object.valid && ((seenFlags >> j) & 1U) &&
                       object.x >= 0 && object.x <= profile.camMaxX &&
                       object.y >= 0 && object.y <= camMaxY;
        if(!blobValid[j])
            continue;

        const int trackerY = object.y << profile.camToMouseShift;
        blobY[j] = ClampTestCoord(map(trackerY, 0, profile.mouseResY,
                                      profile.testOffsetY, profile.testOffsetY + profile.testHeight));

        if(diamond) {
            const int trackerX = object.x << profile.camToMouseShift;
            blobX[j] = ClampTestCoord(map(trackerX, 0, profile.mouseResX,
                                          profile.testOffsetX + profile.testWidth, profile.testOffsetX));
        } else {
            #ifdef USE_SQUARE_ADVANCED
                const int trackerX = (profile.camMaxX - object.x) << profile.camToMouseShift;
            #else
                const int trackerX = object.x << profile.camToMouseShift;
            #endif // USE_SQUARE_ADVANCED
            blobX[j] = ClampTestCoord(map(trackerX, 0, profile.mouseResX,
                                          profile.testOffsetX, profile.testOffsetX + profile.testWidth));
        }
    }

    // Pairing limit: half of the shortest distance between two vertices.
    int32_t minVertexDist2 = std::numeric_limits<int32_t>::max();
    for(uint8_t a = 0; a < 3; ++a) {
        for(uint8_t b = a + 1; b < 4; ++b) {
            const int32_t dx = vertexX[a] - vertexX[b];
            const int32_t dy = vertexY[a] - vertexY[b];
            const int32_t d2 = dx * dx + dy * dy;
            if(d2 < minVertexDist2)
                minVertexDist2 = d2;
        }
    }
    int32_t limit2 = minVertexDist2 / 4; // (distance / 2)^2
    if(limit2 < MIN_PAIR_DISTANCE * MIN_PAIR_DISTANCE)
        limit2 = MIN_PAIR_DISTANCE * MIN_PAIR_DISTANCE;

    int8_t vertexBlob[4] = {-1, -1, -1, -1};
    bool blobUsed[4] = {false, false, false, false};

    for(uint8_t pass = 0; pass < 4; ++pass) {
        int32_t best2 = limit2 + 1;
        int8_t bestVertex = -1;
        int8_t bestBlob = -1;

        for(uint8_t i = 0; i < 4; ++i) {
            if(vertexBlob[i] >= 0)
                continue;
            for(uint8_t j = 0; j < 4; ++j) {
                if(!blobValid[j] || blobUsed[j])
                    continue;
                const int32_t dx = vertexX[i] - blobX[j];
                const int32_t dy = vertexY[i] - blobY[j];
                const int32_t d2 = dx * dx + dy * dy;
                if(d2 < best2) {
                    best2 = d2;
                    bestVertex = (int8_t)i;
                    bestBlob = (int8_t)j;
                }
            }
        }

        if(bestVertex < 0)
            break;
        vertexBlob[bestVertex] = bestBlob;
        blobUsed[bestBlob] = true;
    }

    uint8_t payload[1 + 4 * 5] = {0};
    payload[0] = TEST_BLOBS_VERSION;

    for(uint8_t i = 0; i < 4; ++i) {
        uint8_t* entry = &payload[1 + i * 5];
        if(vertexBlob[i] < 0) {
            testBlobState[i] = TestBlobState_None;
            entry[0] = tracked;
            continue; // not seen: all zero but the tracked flag
        }

        const OpenFIRECamera::ObjectData& object = OpenFIRECamera::Object((uint8_t)vertexBlob[i]);
        uint8_t weakLimit = IR_WEAK_MAX_BRIGHTNESS;
        if(FW_Common::caliIrView && testBlobState[i] == TestBlobState_Weak)
            weakLimit = IR_WEAK_MAX_BRIGHTNESS + IR_WEAK_HYSTERESIS;
        else if(FW_Common::caliIrView && testBlobState[i] == TestBlobState_Good)
            weakLimit = IR_WEAK_MAX_BRIGHTNESS - IR_WEAK_HYSTERESIS;
        const bool weak = object.maxBrightness < weakLimit;
        if(FW_Common::caliIrView)
            testBlobState[i] = weak ? TestBlobState_Weak : TestBlobState_Good;
        else
            testBlobState[i] = TestBlobState_None;

        entry[0] = TEST_BLOB_SEEN | (weak ? TEST_BLOB_WEAK : 0) | tracked;
        entry[1] = object.averageBrightness;
        entry[2] = object.maxBrightness;
        entry[3] = (uint8_t)(object.area & 0xFF);
        entry[4] = (uint8_t)(object.area >> 8);
    }

    OF_Serial::AppSerialSendEvent(OF_Const::sTestBlobs, payload, sizeof(payload));
}

// Largest Perspective value (in absolute terms) mapped exactly by
// MapCalibratedAxis(). Derived from 32-bit integer arithmetic, not tuned:
// with |offset| <= res_x, (value - offset) * res stays within int32_t.
// 271940 is about 35 screen widths: beyond it the gun aims almost parallel
// to the screen, and the cursor is clamped to the screen edge later anyway.
constexpr int32_t CALI_MAP_VALUE_LIMIT = (std::numeric_limits<int32_t>::max() / res_x) - res_x;
static_assert(res_x >= res_y, "CALI_MAP_VALUE_LIMIT assumes res_x is the larger axis");
static_assert(CALI_MAP_VALUE_LIMIT > 0, "res_x too large for 32-bit calibration mapping");

// Maps one Perspective axis to the screen with the calibration offsets.
// lowOffset is the reading taken while aiming at the top (or left) edge,
// highOffset is res minus the reading taken at the bottom (or right) edge:
// the two readings land exactly on 0 and res, as aimed during calibration.
// With zero offsets the result is the plain Perspective value, as before.
// Runs at the camera rate: only 32-bit integer operations, one multiply and
// one divide, like the previous map().
static inline int32_t MapCalibratedAxis(int32_t value, int32_t res, int32_t lowOffset, int32_t highOffset)
{
    // Limited first, so that every result stays small: the moving averages
    // that follow add up to four results without overflowing.
    if(value > CALI_MAP_VALUE_LIMIT)
        value = CALI_MAP_VALUE_LIMIT;
    else if(value < -CALI_MAP_VALUE_LIMIT)
        value = -CALI_MAP_VALUE_LIMIT;

    // A real calibration reads each screen edge within one screen of the LED
    // range, and leaves at least a quarter of the range to the screen.
    // Anything else is a damaged calibration: use the profile as uncalibrated.
    if(lowOffset < -res || lowOffset > res || highOffset < -res || highOffset > res)
        return value;

    const int32_t span = res - lowOffset - highOffset;   // between -res and 3 * res
    if(span < res / 4)
        return value;

    // map(value, lowOffset, res - highOffset, 0, res)
    return ((value - lowOffset) * res) / span;
}

void FW_Common::GetPosition()
{
    const CameraProfile& cameraProfile = OpenFIRECamera::Profile();
    const int CAM_COORD_RES_X = cameraProfile.mouseResX;
    const int CAM_COORD_RES_Y = cameraProfile.mouseResY;

    // Perspective code uses 2 extra precision bits (res_x/res_y are << 2).
    constexpr int PERSPECTIVE_SCALE = 1 << 2;
    constexpr int SCREEN_RES_X = res_x / PERSPECTIVE_SCALE;
    constexpr int SCREEN_RES_Y = res_y / PERSPECTIVE_SCALE;
    const int CAM_TEST_WIDTH = cameraProfile.testWidth;
    const int CAM_TEST_HEIGHT = cameraProfile.testHeight;
    const int CAM_TEST_OFFSET_X = cameraProfile.testOffsetX;
    const int CAM_TEST_OFFSET_Y = cameraProfile.testOffsetY;

    // Target aspect ratio used by Serial AR correction: 4:3 content.
    constexpr int AR_CORRECTION_W = 4;
    constexpr int AR_CORRECTION_H = 3;

    if(OpenFIRECamera::IsReady()) {
        // The IR test view (RunMode_Processing) and the WebApp IR view during calibration
        // (caliIrView) also show blob area and brightness, which need the Extended data
        // format; every other mode keeps Basic.
        // Switched here, right before Read(), so it happens in the camera read context.
        const OpenFIRECamera::DataFormat_e wantedFormat =
            (runMode == FW_Const::RunMode_Processing || caliIrView) ? OpenFIRECamera::DataFormat_Extended
                                                      : OpenFIRECamera::DataFormat_Basic;
        if(OpenFIRECamera::DataFormat() != wantedFormat)
            OpenFIRECamera::SetDataFormat(wantedFormat);

        int error = OpenFIRECamera::Read();
        if(error == OpenFIRECamera::Error_Success) {

            #ifdef USE_MULTI_ONE_EURO_FILTER
                // The filter keeps one history per LED slot, and Square and Diamond
                // use the slots for different LEDs: restart it when the layout changes,
                // so the two layouts are never blended.
                static int filterLayout = -1;
                if(OF_Prefs::profiles[OF_Prefs::currentProfile].irLayout != filterLayout) {
                    filterLayout = OF_Prefs::profiles[OF_Prefs::currentProfile].irLayout;
                    oef_multi.configure(cameraProfile);
                }
            #endif // USE_MULTI_ONE_EURO_FILTER
           
            // if diamond layout, or square
            if(OF_Prefs::profiles[OF_Prefs::currentProfile].irLayout) { // layoutDiamond = 1
                OpenFIREdiamond.begin(OpenFIRECamera::XPositions(), OpenFIRECamera::YPositions(), OpenFIRECamera::Seen());

                // Diamond slots: 0 top, 1 right, 2 bottom, 3 left (see OpenFIRE_Diamond::configure).
                #ifdef USE_MULTI_ONE_EURO_FILTER
                    // Same filter as Square, applied to the four Diamond LEDs.
                    for(int i = 0; i < 4; ++i) {
                        X_in[i] = OpenFIREdiamond.X(i);
                        Y_in[i] = OpenFIREdiamond.Y(i);
                    }

                    oef_multi.process(X_in, Y_in, X_out, Y_out);

                    const float * const diamondX = X_out;
                    const float * const diamondY = Y_out;
                #else
                    // Without the filter the integer positions are passed unchanged, as before.
                    const int diamondX[4] = { OpenFIREdiamond.X(0), OpenFIREdiamond.X(1),
                                              OpenFIREdiamond.X(2), OpenFIREdiamond.X(3) };
                    const int diamondY[4] = { OpenFIREdiamond.Y(0), OpenFIREdiamond.Y(1),
                                              OpenFIREdiamond.Y(2), OpenFIREdiamond.Y(3) };
                #endif // USE_MULTI_ONE_EURO_FILTER

                /*
                OpenFIREper.warp(OpenFIREdiamond.X(0), OpenFIREdiamond.Y(0),
                                 OpenFIREdiamond.X(1), OpenFIREdiamond.Y(1),
                                 OpenFIREdiamond.X(2), OpenFIREdiamond.Y(2),
                                 OpenFIREdiamond.X(3), OpenFIREdiamond.Y(3),
                                 res_x / 2, 0, 0,
                                 res_y / 2, res_x / 2,
                                 res_y, res_x, res_y / 2);
                */
               #ifdef USE_PERSPECTIVE_ADVANCED
    // Adapt Diamond's vertex order to Perspective Advanced.
    // Swap the third and fourth source/destination pairs together.
    OpenFIREper.warp(
        diamondX[0], diamondY[0],
        diamondX[1], diamondY[1],
        diamondX[3], diamondY[3],
        diamondX[2], diamondY[2],

        res_x / 2, 0,
        0,         res_y / 2,
        res_x,     res_y / 2,
        res_x / 2, res_y);
#else
    // Preserve the original order for classic Perspective.
    OpenFIREper.warp(
        diamondX[0], diamondY[0],
        diamondX[1], diamondY[1],
        diamondX[2], diamondY[2],
        diamondX[3], diamondY[3],

        res_x / 2, 0,
        0,         res_y / 2,
        res_x / 2, res_y,
        res_x,     res_y / 2);
#endif

            } else { // layoutSquare = 0
                OpenFIREsquare.begin(OpenFIRECamera::XPositions(), OpenFIRECamera::YPositions(), OpenFIRECamera::Seen());               
               
                #ifdef USE_MULTI_ONE_EURO_FILTER
                    X_in[0] = OpenFIREsquare.X(0);
                    Y_in[0] = OpenFIREsquare.Y(0);
                    X_in[1] = OpenFIREsquare.X(1);
                    Y_in[1] = OpenFIREsquare.Y(1);
                    X_in[2] = OpenFIREsquare.X(2);
                    Y_in[2] = OpenFIREsquare.Y(2);
                    X_in[3] = OpenFIREsquare.X(3);
                    Y_in[3] = OpenFIREsquare.Y(3);          

                    oef_multi.process(X_in, Y_in, X_out, Y_out);

                    OpenFIREper.warp(X_out[0], Y_out[0],
                                 X_out[1], Y_out[1],
                                 X_out[2], Y_out[2],
                                 X_out[3], Y_out[3],
                                 OF_Prefs::profiles[OF_Prefs::currentProfile].TLled, 0,
                                 OF_Prefs::profiles[OF_Prefs::currentProfile].TRled, 0,
                                 OF_Prefs::profiles[OF_Prefs::currentProfile].TLled, res_y,
                                 OF_Prefs::profiles[OF_Prefs::currentProfile].TRled, res_y);
   
                #else
                    OpenFIREper.warp(OpenFIREsquare.X(0), OpenFIREsquare.Y(0),
                                 OpenFIREsquare.X(1), OpenFIREsquare.Y(1),
                                 OpenFIREsquare.X(2), OpenFIREsquare.Y(2),
                                 OpenFIREsquare.X(3), OpenFIREsquare.Y(3),
                                 OF_Prefs::profiles[OF_Prefs::currentProfile].TLled, 0,
                                 OF_Prefs::profiles[OF_Prefs::currentProfile].TRled, 0,
                                 OF_Prefs::profiles[OF_Prefs::currentProfile].TLled, res_y,
                                 OF_Prefs::profiles[OF_Prefs::currentProfile].TRled, res_y);
                #endif // USE_MULTI_ONE_EURO_FILTER

            }

            // EN: Roll of the gun to the SCOPE: only if present, only when it changes, at most every 15 ms.
            // IT: Roll della pistola allo SCOPE: solo se presente, solo quando cambia, al massimo ogni 15 ms.
            if(scope_present)
                OF_Scope::SendRoll(OF_Prefs::profiles[OF_Prefs::currentProfile].irLayout ? OpenFIREdiamond.Ang()
                                                                                          : OpenFIREsquare.Ang());

            // Output mapped to screen resolution because offsets are measured in pixels.
            //
            // Previous formula, kept for reference:
            // mouseX = map(OpenFIREper.getX(), 0, res_x, (0 - OF_Prefs::profiles[OF_Prefs::currentProfile].leftOffset), (res_x + OF_Prefs::profiles[OF_Prefs::currentProfile].rightOffset));
            // mouseY = map(OpenFIREper.getY(), 0, res_y, (0 - OF_Prefs::profiles[OF_Prefs::currentProfile].topOffset), (res_y + OF_Prefs::profiles[OF_Prefs::currentProfile].bottomOffset));
            //
            // Why it was replaced: the offsets are the readings taken during calibration
            // while aiming at the screen edges (top/left reading, res minus bottom/right
            // reading), so those readings must become exactly 0 and res. The previous
            // formula stretched from 0 and res instead: aiming at an edge it returned
            // offset * (offset1 + offset2) / res instead of the edge itself, an error of
            // a few pixels on every calibrated edge (about 3-6 px with typical Square
            // setups, up to 9-19 px). MapCalibratedAxis() puts the two readings exactly
            // on the edges, gives the same result as before at the centre and with zero
            // offsets, and treats a damaged calibration as an uncalibrated profile.
            int32_t perspectiveX = OpenFIREper.getX();
            int32_t perspectiveY = OpenFIREper.getY();
            #ifdef OPENFIRE_CALIBRATION_REFINEMENT
                // LED shape measured with the corner shots: nothing changes while it is zero.
                OpenFIRECalibration::ApplyShape(ProfileShape(OF_Prefs::profiles[OF_Prefs::currentProfile]),
                                                CALI_MAP_VALUE_LIMIT, perspectiveX, perspectiveY);
                // Camera below the sight line (WebApp percent), turned with the gun's tilt:
                // nothing changes at 0 or before a calibration.
                if(OF_Prefs::settings[OF_Const::cameraParallax])
                    OpenFIRECalibration::ApplyParallax(OF_Prefs::settings[OF_Const::cameraParallax] / 100.f,
                                                       OF_Prefs::profiles[OF_Prefs::currentProfile].caliArea,
                                                       OpenFIREper.area(),
                                                       OF_Prefs::profiles[OF_Prefs::currentProfile].irLayout ?
                                                           OpenFIREdiamond.Ang() : OpenFIREsquare.Ang(),
                                                       res_y, CALI_MAP_VALUE_LIMIT, perspectiveX, perspectiveY);
            #endif
            mouseX = MapCalibratedAxis(perspectiveX, res_x,
                                       OF_Prefs::profiles[OF_Prefs::currentProfile].leftOffset,
                                       OF_Prefs::profiles[OF_Prefs::currentProfile].rightOffset);
            mouseY = MapCalibratedAxis(perspectiveY, res_y,
                                       OF_Prefs::profiles[OF_Prefs::currentProfile].topOffset,
                                       OF_Prefs::profiles[OF_Prefs::currentProfile].bottomOffset);

            switch(runMode) {
                case FW_Const::RunMode_Average:
                    // 2 position moving average
                    // moveIndex can be 2 when coming from RunMode_Average2: "moveIndex ^= 1"
                    // would then write past the end of the buffers (index 3) and keep
                    // alternating 3 and 2, freezing the average on stale samples.
                    moveIndex = (moveIndex == 0) ? 1 : 0;
                    moveXAxisArr[moveIndex] = mouseX;
                    moveYAxisArr[moveIndex] = mouseY;
                    mouseX = (moveXAxisArr[0] + moveXAxisArr[1]) / 2;
                    mouseY = (moveYAxisArr[0] + moveYAxisArr[1]) / 2;
                    break;

                case FW_Const::RunMode_Average2:
                    // weighted average of current position and previous 2
                    if(moveIndex < 2)
                        ++moveIndex;
                    else moveIndex = 0;

                    moveXAxisArr[moveIndex] = mouseX;
                    moveYAxisArr[moveIndex] = mouseY;
                    mouseX = (mouseX + moveXAxisArr[0] + moveXAxisArr[1] + moveXAxisArr[2]) / 4;
                    mouseY = (mouseY + moveYAxisArr[0] + moveYAxisArr[1] + moveYAxisArr[2]) / 4;
                    break;

                default:
                    break;
            }

            // Constrain that bisch so negatives don't cause underflow
            int32_t conMoveX = constrain(mouseX, 0, res_x);
            int32_t conMoveY = constrain(mouseY, 0, res_y);

            if(gunMode == FW_Const::GunMode_Run) {
                UpdateLastSeen();

                if(OF_Serial::serialARcorrection) switch(OF_Prefs::profiles[OF_Prefs::currentProfile].aspectRatio) {
                    case OF_Const::ar16_9: {
                        // Fit centered 4:3 content inside a 16:9 display.
                        constexpr int correctedWidth =
                            (res_x * AR_CORRECTION_W * 9) /
                            (AR_CORRECTION_H * 16);

                        constexpr int correctionX =
                            (res_x - correctedWidth) / 2;

                        conMoveX = map(conMoveX, correctionX, res_x - correctionX, 0, 32767);
                        conMoveX = constrain(conMoveX, 0, 32767);
                        conMoveY = map(conMoveY, 0, res_y, 0, 32767);
                        break;
                    }

                    case OF_Const::ar16_10: {
                        // Fit centered 4:3 content inside a 16:10 display.
                        constexpr int correctedWidth =
                            (res_x * AR_CORRECTION_W * 10) /
                            (AR_CORRECTION_H * 16);

                        constexpr int correctionX =
                            (res_x - correctedWidth) / 2;

                        conMoveX = map(conMoveX, correctionX, res_x - correctionX, 0, 32767);
                        conMoveX = constrain(conMoveX, 0, 32767);
                        conMoveY = map(conMoveY, 0, res_y, 0, 32767);
                        break;
                    }

                    case OF_Const::ar3_2: {
                        // Fit centered 4:3 content inside a 3:2 display.
                        constexpr int correctedWidth =
                            (res_x * AR_CORRECTION_W * 2) /
                            (AR_CORRECTION_H * 3);

                        constexpr int correctionX =
                            (res_x - correctedWidth) / 2;

                        conMoveX = map(conMoveX, correctionX, res_x - correctionX, 0, 32767);
                        conMoveX = constrain(conMoveX, 0, 32767);
                        conMoveY = map(conMoveY, 0, res_y, 0, 32767);
                        break;
                    }

                    case OF_Const::ar5_4: {
                        // A 5:4 display is narrower than 4:3, so the correction
                        // is applied vertically instead of horizontally.
                        constexpr int correctedHeight =
                            (res_y * AR_CORRECTION_H * 5) /
                            (AR_CORRECTION_W * 4);

                        constexpr int correctionY =
                            (res_y - correctedHeight) / 2;

                        conMoveX = map(conMoveX, 0, res_x, 0, 32767);
                        conMoveY = map(conMoveY, correctionY, res_y - correctionY, 0, 32767);
                        conMoveY = constrain(conMoveY, 0, 32767);
                        break;
                    }

                    case OF_Const::ar4_3:
                    default:
                        // Output mapped to Mouse resolution
                        conMoveX = map(conMoveX, 0, res_x, 0, 32767);
                        conMoveY = map(conMoveY, 0, res_y, 0, 32767);
                        break;
                } else {
                    // Output mapped to Mouse resolution
                    conMoveX = map(conMoveX, 0, res_x, 0, 32767);
                    conMoveY = map(conMoveY, 0, res_y, 0, 32767);
                }

                bool offXAxis = false;
                bool offYAxis = false;

                if(conMoveX == 0 || conMoveX == 32767)
                    offXAxis = true;
               
                if(conMoveY == 0 || conMoveY == 32767)
                    offYAxis = true;

                if(offXAxis || offYAxis)
                     buttons.offScreen = true;
                else buttons.offScreen = false;

                if(buttons.analogOutput)
                     Gamepad16.moveCam(conMoveX, conMoveY);
                else AbsMouse5.move(conMoveX, conMoveY);

            } else {
                #ifdef OPENFIRE_CALIBRATION_REFINEMENT
                    // Already in the non-Run branch, after a successful Read().
                    // No capture check or extra call is added to the Run path.
                    if(gunMode == FW_Const::GunMode_Calibration) CaptureCalibrationFrame();
                #endif
                if(gunMode == FW_Const::GunMode_Verification) {
                    // Output mapped to Mouse resolution
                    conMoveX = map(conMoveX, 0, res_x, 0, 32767);
                    conMoveY = map(conMoveY, 0, res_y, 0, 32767);

                    AbsMouse5.move(conMoveX, conMoveY);
                    AbsMouse5.report();
                }

                if(millis() - testLastStamp > 50) {
                    testLastStamp = millis();
                    // RAW Camera Output mapped to screen res (1920x1080)
                    // Screen resolution is now dynamically derived from res_x/res_y.
                    int32_t rawX[4];
                    int32_t rawY[4];
                    bool outsideFov[4];
                    int32_t trackerX[4];   // full resolution vertices, for the lens refinement
                    int32_t trackerY[4];

                    // RAW Output for viewing in processing sketch mapped to 1920x1080 screen resolution
                    for (int i = 0; i < 4; ++i) {
                        int pointX;
                        int pointY;

                        if(OF_Prefs::profiles[OF_Prefs::currentProfile].irLayout) {
                            pointX = OpenFIREdiamond.X(i);
                            pointY = OpenFIREdiamond.Y(i);

                            rawX[i] = map(pointX, 0, CAM_COORD_RES_X,
                                          CAM_TEST_OFFSET_X + CAM_TEST_WIDTH, CAM_TEST_OFFSET_X);
                            rawY[i] = map(pointY, 0, CAM_COORD_RES_Y,
                                          CAM_TEST_OFFSET_Y, CAM_TEST_OFFSET_Y + CAM_TEST_HEIGHT);
                        } else {
                            pointX = OpenFIREsquare.X(i);
                            pointY = OpenFIREsquare.Y(i);

                            rawX[i] = map(pointX, 0, CAM_COORD_RES_X,
                                          CAM_TEST_OFFSET_X, CAM_TEST_OFFSET_X + CAM_TEST_WIDTH);
                            rawY[i] = map(pointY, 0, CAM_COORD_RES_Y,
                                          CAM_TEST_OFFSET_Y, CAM_TEST_OFFSET_Y + CAM_TEST_HEIGHT);
                        }

                        outsideFov[i] =
                            pointX < 0 || pointX > cameraProfile.mouseMaxX ||
                            pointY < 0 || pointY > cameraProfile.mouseMaxY;
                        trackerX[i] = pointX;
                        trackerY[i] = pointY;
                    }

                    // WebApp lens refinement (IR test with irTestFlagLens): the vertices only.
                    // complete = measured vertices of this camera read (no spring, no retained
                    // or estimated geometry); otherwise the tracker's vertices, only to draw.
                    if(runMode == FW_Const::RunMode_Processing && lensSamples) {
                        const bool diamond = OF_Prefs::profiles[OF_Prefs::currentProfile].irLayout != 0;
                        #ifdef OPENFIRE_CALIBRATION_REFINEMENT
                            const bool complete = LensMeasuredVertices(diamond, trackerX, trackerY);
                        #else
                            const bool complete = false;   // no measured geometry in this build
                        #endif
                        SendLensSample(trackerX, trackerY, diamond, complete);
                    } else
                    // IR test view, and calibration with the WebApp IR view.
                    if(runMode == FW_Const::RunMode_Processing || caliIrView) {
                        int mouseXscaled = mouseX / PERSPECTIVE_SCALE;
                        int mouseYscaled = mouseY / PERSPECTIVE_SCALE;

                        // Encode outside-FOV state in bit 0 of each transmitted X coordinate.
                        // Even X = inside FOV, odd X = outside FOV. rawX/rawY stay unchanged.
                        int serialX[4];
                        for(int i = 0; i < 4; ++i)
                            serialX[i] = rawX[i] * 2 + (outsideFov[i] ? 1 : 0);

                        int testMedianX;
                        int testMedianY;

                        if(OF_Prefs::profiles[OF_Prefs::currentProfile].irLayout) {
                            testMedianX = map(OpenFIREdiamond.testMedianX(), 0, CAM_COORD_RES_X,
                                              CAM_TEST_OFFSET_X + CAM_TEST_WIDTH, CAM_TEST_OFFSET_X);
                            testMedianY = map(OpenFIREdiamond.testMedianY(), 0, CAM_COORD_RES_Y,
                                              CAM_TEST_OFFSET_Y, CAM_TEST_OFFSET_Y + CAM_TEST_HEIGHT);
                        } else {
                            testMedianX = map(OpenFIREsquare.testMedianX(), 0, CAM_COORD_RES_X,
                                              CAM_TEST_OFFSET_X, CAM_TEST_OFFSET_X + CAM_TEST_WIDTH);
                            testMedianY = map(OpenFIREsquare.testMedianY(), 0, CAM_COORD_RES_Y,
                                              CAM_TEST_OFFSET_Y, CAM_TEST_OFFSET_Y + CAM_TEST_HEIGHT);
                        }

                        uint8_t payload[sizeof(int) * 12];
                        memcpy(&payload[0],  &serialX[0],   sizeof(int));
                        memcpy(&payload[4],  &rawY[0],      sizeof(int));
                        memcpy(&payload[8],  &serialX[1],   sizeof(int));
                        memcpy(&payload[12], &rawY[1],      sizeof(int));
                        memcpy(&payload[16], &serialX[2],   sizeof(int));
                        memcpy(&payload[20], &rawY[2],      sizeof(int));
                        memcpy(&payload[24], &serialX[3],   sizeof(int));
                        memcpy(&payload[28], &rawY[3],      sizeof(int));
                        memcpy(&payload[32], &mouseXscaled, sizeof(int));
                        memcpy(&payload[36], &mouseYscaled, sizeof(int));
                        memcpy(&payload[40], &testMedianX,  sizeof(int));
                        memcpy(&payload[44], &testMedianY,  sizeof(int));

                        // Blob data first: sTestCoords makes the App redraw.
                        if(OpenFIRECamera::DataFormat() == OpenFIRECamera::DataFormat_Extended)
                            SendTestBlobs(rawX, rawY, OF_Prefs::profiles[OF_Prefs::currentProfile].irLayout != 0, cameraProfile);

                        OF_Serial::AppSerialSendEvent(
                            OF_Const::sTestCoords, payload, sizeof(payload));
                    }

                    #ifdef USES_DISPLAY
                        /*
                        for(int i = 0; i < 4; ++i) {
                            rawX[i] = map(rawX[i],
                                CAM_TEST_OFFSET_X,
                                CAM_TEST_OFFSET_X + CAM_TEST_WIDTH,
                                0, SCREEN_RES_X);

                            rawY[i] = map(rawY[i],
                                CAM_TEST_OFFSET_Y,
                                CAM_TEST_OFFSET_Y + CAM_TEST_HEIGHT,
                                0, SCREEN_RES_Y);
                        }
                        */
                        OLED.DrawVisibleIR(rawX, rawY,
                            (gunMode == FW_Const::GunMode_Calibration ||
                             gunMode == FW_Const::GunMode_Verification)
                                ? ExtDisplay::IRDraw_Overlay : ExtDisplay::IRDraw_Clear);
                    #endif // USES_DISPLAY
                }
            }
        } else if(error != OpenFIRECamera::Error_DataMismatch)
            PrintIrError();
    } else PrintIrError();
}

void FW_Common::PrintIrError()
{
    // set flag to warn desktop app when docking
    const bool firstError = !camNotAvailable;
    if(firstError)
        camNotAvailable = true;

    const uint8_t error = OF_Const::sErrCam;
    if(firstError && OF_Serial::AppSerialSendEvent(OF_Const::sError, &error, 1)) {
        camWarningTimestamp = millis();
        return;
    }

    if(millis() - camWarningTimestamp > CAM_WARNING_INTERVAL) {
        if(!OF_Serial::AppSerialSendEvent(OF_Const::sError, &error, 1)) {
            // EN: Text for debugging only: over the wireless link every send also restarts the standby timeout.
            // IT: Testo solo per il debug: in wireless ogni invio fa anche ripartire il tempo di standby.
            #ifdef DEBUG_SERIAL
            Serial.println("CAMERROR: Not available");
            #endif // DEBUG_SERIAL
        }
        camWarningTimestamp = millis();
    }
}

void FW_Common::UpdateLastSeen()
{
    if(OF_Prefs::profiles[OF_Prefs::currentProfile].irLayout) {
        if(lastSeen != OpenFIREdiamond.seen()) {
            #ifdef MAMEHOOKER
            if(!OF_Serial::serialMode) {
            #endif // MAMEHOOKER
                #ifdef LED_ENABLE
                if(!lastSeen && OpenFIREdiamond.seen())
                    OF_RGB::LedOff();
                else if(lastSeen && !OpenFIREdiamond.seen())
                    OF_RGB::SetLedPackedColor(OF_RGB::IRSeen0Color);
                #endif // LED_ENABLE
            #ifdef MAMEHOOKER
            }
            #endif // MAMEHOOKER

            lastSeen = OpenFIREdiamond.seen();
        }
    } else {
        if(lastSeen != OpenFIREsquare.seen()) {
            #ifdef MAMEHOOKER
            if(!OF_Serial::serialMode) {
            #endif // MAMEHOOKER
                #ifdef LED_ENABLE
                if(!lastSeen && OpenFIREsquare.seen())
                    OF_RGB::LedOff();
                else if(lastSeen && !OpenFIREsquare.seen())
                    OF_RGB::SetLedPackedColor(OF_RGB::IRSeen0Color);
                #endif // LED_ENABLE
            #ifdef MAMEHOOKER
            }
            #endif // MAMEHOOKER
            lastSeen = OpenFIREsquare.seen();
        }
    }
}

bool FW_Common::SelectCalProfile(const int &profile)
{
    if(profile >= PROFILE_COUNT)
        return false;

    if(OF_Prefs::currentProfile != profile) {
        stateFlags |= FW_Const::StateFlag_PrintSelectedProfile;
        OF_Prefs::currentProfile = profile;
    }

    SetMode(gunMode);

    OpenFIREper.source(OF_Prefs::profiles[profile].adjX, OF_Prefs::profiles[profile].adjY);                                                          
    OpenFIREper.deinit(0);

    // set IR sensitivity
    if(OF_Prefs::profiles[profile].irSens <= OpenFIRECamera::Sensitivity_Max)
        SetIrSensitivity((OpenFIRECamera::Sensitivity_e)OF_Prefs::profiles[profile].irSens);

    // set run mode
    if(OF_Prefs::profiles[profile].runMode < FW_Const::RunMode_Count)
        SetRunMode((FW_Const::RunMode_e)OF_Prefs::profiles[profile].runMode);

    #ifdef USES_DISPLAY
        if(gunMode != FW_Const::GunMode_Docked)
            OLED.TopPanelUpdate("Using ", OF_Prefs::profiles[profile].name);
    #endif // USES_DISPLAY
 
    #ifdef LED_ENABLE
        SetLedColorFromMode();
    #endif // LED_ENABLE

    // enable save to allow setting new default profile
    stateFlags |= FW_Const::StateFlag_SavePreferencesEn;
    return true;
}

#ifdef LED_ENABLE
void FW_Common::SetLedColorFromMode()
{
    switch(gunMode) {
    case FW_Const::GunMode_Calibration:
        OF_RGB::SetLedPackedColor(OF_RGB::CalModeColor);
        break;
    case FW_Const::GunMode_Pause:
        OF_RGB::SetLedPackedColor(OF_Prefs::profiles[OF_Prefs::currentProfile].color);
        break;
    case FW_Const::GunMode_Run:
        if(lastSeen)
             OF_RGB::LedOff();
        else OF_RGB::SetLedPackedColor(OF_RGB::IRSeen0Color);
        break;
    default:
        break;
    }
}
#endif // LED_ENABLE

#ifdef USES_DISPLAY
void FW_Common::RedrawDisplay()
{
    if(gunMode == FW_Const::GunMode_Docked)
        OLED.ScreenModeChange(ExtDisplay::Screen_Docked);
    else if(gunMode == FW_Const::GunMode_Pause) {
        OLED.ScreenModeChange(ExtDisplay::Screen_Pause);
        if(OF_Prefs::toggles[OF_Const::simplePause])
            OLED.PauseListUpdate(ExtDisplay::ScreenPause_Save);
        else OLED.PauseScreenShow(OF_Prefs::currentProfile,
                                  OF_Prefs::profiles[0].name,
                                  OF_Prefs::profiles[1].name,
                                  OF_Prefs::profiles[2].name,
                                  OF_Prefs::profiles[3].name);
    }
}
#endif // USES_DISPLAY

void FW_Common::SetIrSensitivity(const int &sensitivity)
{
    if(sensitivity > OpenFIRECamera::Sensitivity_Max)
        return;

    if(OF_Prefs::profiles[OF_Prefs::currentProfile].irSens != sensitivity) {
        OF_Prefs::profiles[OF_Prefs::currentProfile].irSens = sensitivity;
        stateFlags |= FW_Const::StateFlag_SavePreferencesEn;
    }

    OpenFIRECamera::SetSensitivity((OpenFIRECamera::Sensitivity_e)sensitivity);

}

void FW_Common::SetIrLayout(const int &layout)
{
    // Valid layouts are the OF_Const layout enum (layoutSquare, layoutDiamond).
    if(layout >= OF_Const::layoutTypes)
        return;

    if(OF_Prefs::profiles[OF_Prefs::currentProfile].irLayout != layout) {
        OF_Prefs::profiles[OF_Prefs::currentProfile].irLayout = layout;

        SetMode(gunMode);

        OpenFIREper.deinit(0);

        stateFlags |= FW_Const::StateFlag_SavePreferencesEn;
    }
}

int FW_Common::SavePreferences()
{
    // Unless the user's Docked,
    // Only allow one write per pause state until something changes.
    // Extra protection to ensure the same data can't write a bunch of times.
    if(gunMode != FW_Const::GunMode_Docked) {
        if(!(stateFlags & FW_Const::StateFlag_SavePreferencesEn))
            return OF_Prefs::Error_Success;

        stateFlags &= ~FW_Const::StateFlag_SavePreferencesEn;

        #ifdef USES_DISPLAY
            if(OLED.display != nullptr)
                OLED.ScreenModeChange(ExtDisplay::Screen_Saving);
        #endif // USES_DISPLAY
    }

    int saveResult = OF_Prefs::SaveProfiles();

    if(saveResult == OF_Prefs::Error_Success) {
        #ifdef MAMEHOOKER
        int result = OF_Serial::SaveUserToggles();
        #else
        int result = OF_Prefs::SaveToggles();
        #endif // MAMEHOOKER
        if(saveResult == OF_Prefs::Error_Success &&
           result != OF_Prefs::Error_Success)
             saveResult = result;

        if(OF_Prefs::toggles[OF_Const::customPins]) {
            result = OF_Prefs::SavePins();
            if(saveResult == OF_Prefs::Error_Success &&
               result != OF_Prefs::Error_Success)
                saveResult = result;
        }

        result = OF_Prefs::SaveSettings();
        if(saveResult == OF_Prefs::Error_Success &&
           result != OF_Prefs::Error_Success)
            saveResult = result;

        result = OF_Prefs::SaveButtons();
        if(saveResult == OF_Prefs::Error_Success &&
           result != OF_Prefs::Error_Success)
            saveResult = result;

        result = OF_Prefs::SaveUSBID();
        if(saveResult == OF_Prefs::Error_Success &&
           result != OF_Prefs::Error_Success)
            saveResult = result;
    }

    // During an App commit the pin map in RAM may not be active yet.
    // Report the result through the protocol; do not drive LEDs/OLED here.
    if(dockedSaving)
        return saveResult;

    if(saveResult == OF_Prefs::Error_Success) {

        #ifdef USES_DISPLAY
            OLED.ScreenModeChange(ExtDisplay::Screen_SaveSuccess);
        #endif // USES_DISPLAY

        if(gunMode != FW_Const::GunMode_Docked)
            Serial.println("Settings saved to Flash"), Serial.flush();
        
        #ifdef LED_ENABLE
            for(uint i = 0; i < 3; ++i) {
                OF_RGB::LedUpdate(25,25,255);
                delay(55);
                OF_RGB::LedOff();
                delay(40);
            }
        #endif // LED_ENABLE

        #ifdef USES_DISPLAY
            RedrawDisplay();
        #endif // USES_DISPLAY

        SetMode(gunMode);

        return OF_Prefs::Error_Success;
    } else {
        // Failed: allow another try in the same pause.
        if(gunMode != FW_Const::GunMode_Docked)
            stateFlags |= FW_Const::StateFlag_SavePreferencesEn;

        #ifdef USES_DISPLAY
            OLED.ScreenModeChange(ExtDisplay::Screen_SaveError);
        #endif // USES_DISPLAY

        // TODO: reimpl a detailed error string
        if(gunMode != FW_Const::GunMode_Docked)
            Serial.println("Error saving Preferences to Flash.");

        #ifdef LED_ENABLE
            for(uint i = 0; i < 2; ++i) {
                OF_RGB::LedUpdate(255,10,5);
                delay(145);
                OF_RGB::LedOff();
                delay(60);
            }
        #endif // LED_ENABLE

        #ifdef USES_DISPLAY
            RedrawDisplay();
        #endif // USES_DISPLAY

        return saveResult;

    }
}

void FW_Common::UpdateBindings(const bool &rebindStrSel)
{
    switch(gunMode) {
    case FW_Const::GunMode_Run:
        buttons.ReleaseAll();
        break;
    case FW_Const::GunMode_Docked:
    case FW_Const::GunMode_Init:
        // Updates pins
        for(int i = 0; i < ButtonCount; ++i)
            LightgunButtons::ButtonDesc[i].pin = OF_Prefs::pins[i];
        // Inputs read inverted (normally closed contacts): only with custom pins, never with board presets
        LightgunButtons::invertMask = OF_Prefs::toggles[OF_Const::customPins] ? OF_Prefs::settings[OF_Const::inputInvertMask] : 0;
        break;
    default:
        break;
    }

    if(rebindStrSel) {
        #if defined(PLAYER_START) && defined(PLAYER_SELECT)
        playerStartBtn = PLAYER_START;
        playerSelectBtn = PLAYER_SELECT;
        #else
        if(OF_Prefs::usb.devicePID > 0 && OF_Prefs::usb.devicePID < 5) {
            playerStartBtn = OF_Prefs::usb.devicePID + '0';
            playerSelectBtn = OF_Prefs::usb.devicePID + '4';
        } else {
            playerStartBtn = '1';
            playerSelectBtn = '5';
        }
        #endif // PLAYER_NUMBER
    }

    for(int i = 0; i < ButtonCount; ++i)
        memcpy(&LightgunButtons::ButtonDesc[i].reportType,
               OF_Prefs::backupButtonDesc[i],
               sizeof(OF_Prefs::backupButtonDesc[0]));

    // Updates button functions for low-button mode
    if(OF_Prefs::toggles[OF_Const::lowButtonsMode]) {
        memcpy(&LightgunButtons::ButtonDesc[FW_Const::BtnIdx_A].reportType2,
               OF_Prefs::backupButtonDesc[FW_Const::BtnIdx_Start],
               2);
        memcpy(&LightgunButtons::ButtonDesc[FW_Const::BtnIdx_B].reportType2,
               OF_Prefs::backupButtonDesc[FW_Const::BtnIdx_Select],
               2);
    }

    #ifdef MAMEHOOKER
    if(OF_Serial::serialMappingsOffscreenShot) {
        memcpy(&LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Trigger].reportType2,
               OF_Prefs::backupButtonDesc[FW_Const::BtnIdx_A],
               sizeof(LightgunButtons::Desc_s::reportType)*2);

        // remap bindings for low button users to make e.g. VCop 3 playable with 1 btn + pedal
        if(OF_Prefs::toggles[OF_Const::lowButtonsMode])
            memcpy(&LightgunButtons::ButtonDesc[FW_Const::BtnIdx_A].reportType,
                   OF_Prefs::backupButtonDesc[FW_Const::BtnIdx_Reload],
                   sizeof(LightgunButtons::Desc_s::reportType)*2);
    }

    if(OF_Serial::serialMappingsPedalMode) switch(OF_Serial::serialMappingsPedalMode) {
    case 1:
        memcpy(&LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Pedal].reportType,
               OF_Prefs::backupButtonDesc[FW_Const::BtnIdx_A],
               sizeof(OF_Prefs::backupButtonDesc[0]));
        break;
    case 2:
        memcpy(&LightgunButtons::ButtonDesc[FW_Const::BtnIdx_Pedal].reportType,
               OF_Prefs::backupButtonDesc[FW_Const::BtnIdx_B],
               sizeof(OF_Prefs::backupButtonDesc[0]));
        break;
    default:
        break;
    }
    #endif // MAMEHOOKER

    UpdateStartSelect();
}

void FW_Common::UpdateStartSelect()
{
    uint8_t *btnMatchedPtr;
    for(int i = 0; i < ButtonCount; ++i) {
        do {
            btnMatchedPtr = (uint8_t*)memchr(&LightgunButtons::ButtonDesc[i].reportCode, 0xFF, sizeof(OF_Prefs::backupButtonDesc[i])-1);
            if(btnMatchedPtr != nullptr)
                *btnMatchedPtr = playerStartBtn;
        } while(btnMatchedPtr != nullptr);

        do {
            btnMatchedPtr = (uint8_t*)memchr(&LightgunButtons::ButtonDesc[i].reportCode, 0xFE, sizeof(OF_Prefs::backupButtonDesc[i])-1);
            if(btnMatchedPtr != nullptr)
                *btnMatchedPtr = playerSelectBtn;
        } while(btnMatchedPtr != nullptr);
    }
}


// ============ [ESP32_PORT] ============
// Restoration of Serial after definition for serial connections / ripristino di Serial dopo definizione per connessione seriali
#ifdef OPENFIRE_WIRELESS_ENABLE
    #undef Serial
    #ifdef AUX_SERIAL
        #define Serial AUX_SERIAL
        #undef AuxSerial
    #endif
#endif // OPENFIRE_WIRELESS_ENABLE
// ============ [ESP32_PORT] ============
// End restoration of Serial after definition for serial connections / fine ripristino di Serial dopo definizione per connessione seriali
