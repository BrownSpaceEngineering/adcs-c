# ADCS constants to verify before flight

Compiled 2026-12-06 from the flight code (adcs-c `fsw-task-mc` 9fdfe21, PVDXosV2 `adcs-integration`). "adcs-c" paths are
relative to this repo; "PVDXos" paths to `PVDXosV2/src`. ★ = top-5 risk.

## Read first
1. **Flight pointing never uses the inertia matrix.** `new_pd()` (src/newpointing.c) computes
   `m = B x (kp (z x nadir) - kd w)` with no J. `pd_loop()` / `PD_INERTIA` (src/pd.c) are compiled but unused. Inertia
   matters through gain tuning: the Monte Carlo and the B-dot gain sizing use src/plant.c `J_SC`.
2. **The two inertia matrices are different objects, not one matrix in different axes.** Their principal moments
   differ: `J_SC` 0.0117 / 0.0305 / 0.0364 (big product Jxz = +3.67e-3, smallest axis Z) vs `PD_INERTIA`
   0.0104 / 0.0241 / 0.0301 (big product Jyz = -3.65e-3, smallest axis Y). The Simulink dictionary
   `vehicle.inertia` is still `eye(3)`, mass 1 (placeholder).
3. **Z coil limit mismatch.** `NEW_PD_MAX_DIPOLE` Z = 0.11 A m^2, but k x Imax = 1.02 x 0.104 = 0.106, so the current
   clamp limits Z. B-dot has no dipole clamp (up to 0.41 A m^2 on X/Y).
4. **The real step is ~0.12 s, not 0.1 s.** 100 ms coil-on + 10 ms settle + >= 8 ms magnetometer conversion + compute.
   Tick-counted constants (1 s B-dot cycle, 50-tick hand-off, 10-min spin-up window) run ~20% slow.

## Top 5 risks
1. ★ Coil polarity and coil-to-channel wiring (a reversed coil makes B-dot spin up)
2. ★ Magnetometer and gyro mounting maps (magnetometer map is a mirror, det -1)
3. ★ Coil current scale: full-duty current, k, Imax, battery-voltage dependence
4. ★ Photodiode wiring order, normals and volt thresholds
5. ★ Magnetic cleanliness at the magnetometer: hard iron, rod remanence / soft iron, coil decay time

## Mechanical / CAD

| Constant | Value | Where | Meaning | Ask / verify | Risk if wrong |
|---|---|---|---|---|---|
| `J_SC` (sim inertia) | diag 0.02973 / 0.03641 / 0.01243, Jxz +3.67e-3, Jyz -2.85e-4 kg m^2 | src/plant.c:22-24; tools/mc/run_mc.py:36 | Inertia for simulation and gain tuning | CAD flight-config tensor: about the CoM? product sign (+ or - integral xz dm)? which CAD axis is body +Z? ("symmetric part of the block value" hints at a sign mix-up) | Gains tuned for the wrong satellite |
| `PD_INERTIA` | diag 0.03005 / 0.01143 / 0.02305, Jyz -3.65e-3 | src/pd.c:5-7 | Older inertia, unused | Which CAD version? Delete or match `J_SC` | Confusion |
| `vehicle.inertia` / mass | eye(3), 1 kg | ModelConfiguration/asbCubeSatModelData.sldd | Simulink placeholder | Fill in CAD values or confirm the .slx overrides | Simulink uses the wrong body |
| J uncertainty | +-20%, axes <= 10 deg | tools/mc/run_mc.py:104-109 | Error range the gains were tested for | Could harness / battery / deployables move it more? | Gains not robust |
| `J_min` for B-dot gain | 0.0124 kg m^2 | src/body.c:35-37 | Smallest inertia used to size B-dot gain | Confirm with final CAD | Slow detumble |
| Body +Z = antenna, to nadir | z = {0,0,1} | src/newpointing.c:67; include/sensor_frames.h:14 | Controller points body +Z at Earth | Is +Z really the antenna face, and CAD +Z = this +Z? | Points the wrong face |
| ★ Photodiode normals | 18 unit vectors "from CAD" | src/photodiode_determination.c:16-37 | Direction each sun sensor faces | Re-export from flight CAD in the same body frame; lamp spot-check on flatsat | Wrong sun vector |
| `ANGLE_BAD_INDEX` | 1 (pin 2) | src/photodiode_determination.c:10,20 | Excluded for bad mounting angle | Still true on the flight board? | Lose / misuse a sensor |
| Magnetometer-to-rod distance | implicit | include/sensor_frames.h:9-13 | Rods near the magnetometer bend the field it sees | Distances to rods and battery; measure B coils off / on | Bias the cal can't fix |

## Electrical / Hardware

| Constant | Value | Where | Meaning | Ask / verify | Risk if wrong |
|---|---|---|---|---|---|
| ★ Coil polarity | +duty = PWM on IN1 = +moment | PVDXos tasks/adcs/adcs_task.c (TODO blocked on HW); drivers/magnetorquer/magnetorquer_driver.h:15 | Positive duty pushes dipole along +body axis | Drive each coil +, read magnetometer / compass. Fixable from ground (SET_ADCS_CONFIG) | B-dot spins up |
| ★ Coil-to-axis wiring | X = TCC0 CC0/1, Y = TCC0 CC2/3, Z = TCC1 CC0/1; body X = C2, Y = C1, Z = air | magnetorquer_driver.h:10-13; sensor_frames.h:9-13 | Which coil each channel drives | Schematic check | Torque on the wrong axis |
| ★ `MTQ_FULL_DUTY_CURRENT_A` | {0.156, 0.156, 0.104} A | PVDXos tasks/adcs/adcs_task.c:59-60 (TODO) | Current at 100% PWM (= V/R) | Measure at 100% duty per coil; which rail powers the DRV8837s (V/R varies with battery voltage, not corrected) | Dipole scale error |
| ★ `Imax_default` | {0.156, 0.156, 0.104} A | src/moments2currents.c:21 | Current clamp (= full duty) | Safe continuous current per coil (thermal / power) | Overheat / power budget |
| ★ Coil gain k | {2.6, 2.6, 1.02} A m^2/A | src/moments2currents.c:16-20 | Dipole per amp | Measure dipole vs current; rod saturation at 0.156 A? (sim tested +-20%) | Dipole scale error |
| `MTQ_REFERENCE_TEMP_C` | 20 C | adcs_task.c:63-64 (TODO) | Temperature of the full-duty measurement | What temperature was it measured at? | Temp correction offset |
| `MTQ_COIL_TEMP_COEFF_PER_C` | 0.00393 /C | adcs_task.c:65 | Copper resistance tempco | Confirm copper | Small |
| Coil temperature source | battery pack temp (fuel gauge) | adcs_task.c | Stand-in for coil temperature | Coil thermistor? How far can coil and pack differ? | Current error at extremes |
| ★ `MTQ_DECAY_MS` / coil tau | 10 ms / 2 ms placeholder | magnetorquer_driver.h:34-38 (TODO); adcs_task.h:29 | Coil current gone before the magnetometer reads | Measure L, R; scope the decay; rod remanence | Corrupted field readings |
| PWM frequency | 150 Hz | ASF/config/hpl_tcc_config.h | Coil PWM rate | Scope PWM and coil current (linear in duty?) | Current not proportional to duty |
| `PHD_VREF_V` | 3.3 V | drivers/photodiode/photodiode_driver.h:23 | ADC reference | Measure VDDANA | All volt thresholds shift |
| `PHD_ADC_FS`, averaging | 4095, 4 | photodiode_driver.h:22,24 | ADC scale | Confirm 12-bit mode | Volt scale error |
| ★ Photodiode channel order | PHD_n -> PHOTODIODES[n] | photodiode_driver.h:9-10; adcs_task.c (TODO) | Wiring of each diode to the ADC | Light one diode at a time | Scrambled sun vector |
| ★ `MAX_READING` | 1.7 V | src/photodiode_determination.c:13 | Full-sun voltage; > 2.125 V rejected as railed | Measure in real sun / calibrated lamp through the flight front-end | Sun never seen |
| ★ `MIN_READING` | 0.17 V | photodiode_determination.c:14 | Dark threshold; sunlight = >= 3 pairs above it | Measure dark and albedo levels | False sunlight / eclipse |
| `BODY_PD_NEG_TOL` | 0.05 V | include/body.h:53 | Negative offset allowed | Measure dark ADC offset | Good diodes rejected |
| `BROKEN_DIODE_INDEX` | 10 (pin 11) | photodiode_determination.c:9 | Hard-coded broken diode | Broken on the FLIGHT board? Others? (not ground-changeable) | Lose / misuse a diode |
| Diode cosine model | same k, no offset | photodiode_determination.c:133-172 | All diodes identical and linear | Measure per-diode gain and angular response | Sun vector error |
| Gyro CRC | not checked (TODO) | PVDXos drivers/gyro/gyro_driver.c:645-647 | Corrupt SPI frames pass | Enable after bench test | Rare bad sample |
| Shared SPI speed | ~50 kHz | drivers/magnetometer/magnetometer_driver.c:9-23 | Mag and gyro bus | Confirm speed (slower = longer dt) | dt grows |

## Sensors

| Constant | Value | Where | Meaning | Ask / verify | Risk if wrong |
|---|---|---|---|---|---|
| ★ `MAG_AS_BUILT` | (U8, U9, U10), codes {1,2,3}, det +1. Verified 2026-12-13 (six-face coil test + up/down flips); was {1,2,-3} | src/sensor_frames.c:5-8 | Magnetometer axes to body | Done: six-face coil test. Fixable by uplink | Wrong attitude; B-dot pumps energy |
| ★ RM3100 register order | "opposite from documentation" | PVDXos drivers/magnetometer/magnetometer_driver.h:17 | Which channel becomes U8/U9/U10 | Magnet on each axis | Axes swapped |
| ★ `GYRO_AS_BUILT` | (-gy, -gx, -gz), codes {-2,-1,-3} | src/sensor_frames.c:9-12 | Gyro axes to body | Turntable about each axis | Wrong rate |
| Magnetometer cycle count / gain | 200 / 74.9 LSB/uT | magnetometer_driver.h:62,69; .c:103 | Count-to-uT | Datasheet + known field | Scale error |
| `ADCS_MAG_CONVERSION_MS` | 8 ms (+10 retries) | adcs_task.c:56-57 | Wait for a reading | Time on hardware | Missed reads |
| Gyro sensitivity | 1600 LSB/dps | PVDXos drivers/gyro/gyro_driver.h:31 | Count-to-dps | Read back config; turntable | Rate scale error |
| Gyro LPF | 13 Hz | gyro_driver.h:27 | Filter before ~9 Hz sampling | Read back | Noise |
| Gyro turn-on bias | 3-sigma 0.4 deg/s per axis | run_mc.py:37; include/body.h:182-183 | Bias the filter learns; sizes gates | Measure flight unit | Gates mis-sized |
| Gyro noise (filter Q) | ARW 0.4 mdps/rtHz, BI 0.5 deg/h | src/body.c:63-76 | Process noise | Allan variance of the flight gyro | Filter mis-trusts gyro |
| Magnetometer noise / hard iron (sim) | 30-50 nT / +-500 nT | plant.c; run_mc.py:150-151 | Sim assumptions | Measure assembled, coils off | Filter tuning / pointing |
| Gyro stuck / spike gates | step 0.02 rad/s, 10 ticks; 10 identical = stuck | include/body.h:40-44 | Fault detection | Noise > 1 LSB? | False faults |

## Systems / Mission

| Constant | Value | Where | Meaning | Ask / verify | Risk if wrong |
|---|---|---|---|---|---|
| Altitude | 380-650 km (assumed) | run_mc.py:134-136 | Range tested | Launch provider orbit | Untested orbit |
| Inclination | 51.1-52.1 deg (ISS assumed) | run_mc.py:130-137 | Field geometry | Confirm launch | Weak control authority |
| Tip-off rate | <= 30 deg/s | run_mc.py:143 | Starting tumble tested | Deployer spec | Slow detumble |
| ★ Residual dipole | sim 4-15 mA m^2; flight assumes 0 | plant.c:47,61; run_mc.py:164 | Satellite's own magnetism | Magnetic cleanliness / dipole measurement | Disturbance torque |
| ★ Coil -> magnetometer coupling | 0-2 uT/A | run_mc.py:166 | Coils disturbing the magnetometer | Measure B with each coil on / off | Bad dB/dt, bad cal |
| ★ `BODY_MAGCAL_MAX_UT` | 10 uT | include/body.h:72 | Larger hard-iron estimates rejected | Assembled bias above ~10 uT never calibrates | Magnetometer unusable |
| ★ `BODY_MAG_NORM_TOL_FRAC` | 25% | include/body.h:47 | Readings far from model rejected | Bias above ~6 uT rejected before cal converges | Points with no magnetometer |
| Ground time needed | time_valid = time_from_ground && ... | adcs_task.c | B-dot only after a reboot until ground time | Ops: how often is time uplinked? | No pointing after resets |
| Clock vs TLE window | -2 / +50 days | include/body.h:116-117 | Time this far from the TLE epoch rejected | Agree on TLE uplink cadence | Old TLE / no pointing |
| `ADCS_TLE_MAX_RESTORE_AGE_DAYS` | 14 | adcs_task.c:49 | Saved TLE older than this not restored | Match uplink schedule | No orbit after reboot |
| `DELTA_AT` | 37 s | src/sgp4_init.c:9 | Leap seconds | Check IERS before launch | Tiny |
| `GRAV_MODEL` | WGS-72 | src/sgp4_init.c:7 | Must match TLE source | Confirm Space-Track TLEs | Orbit error |
| WMM2025 | valid to 2030.0, no date check | include/magnetosphere.h:5 | Field model | Mission ends before 2030, or add a check | Field model degrades |
| Frame GCRF -> ECEF (GMST only) | no precession / nutation | src/magnetosphere.c:199-206 | ~0.35 deg field-direction error | Fine unless pointing spec tightens | Small bias |
| `ADCS_LOOP_PERIOD_MS` | 100 ms + 10 ms + read | PVDXos tasks/adcs/adcs_task.h:28-29 | Real step ~0.12 s vs 0.1 s assumed | Measure dt on hardware | Timing ~20% off |
| `ADCS_SUNLIGHT_DEBOUNCE_STEPS` | 10 | adcs_task.c:52 | Sunlight / eclipse debounce | State-machine owner | Mode flapping |

## ADCS-internal tuning (ours; listed so nobody mistakes them for hardware values)

| Constant | Value | Where | Note |
|---|---|---|---|
| `NEW_PD_MAX_DIPOLE` | {0.32, 0.32, 0.11} | src/newpointing.c:16 | Set from measured k x safe Imax |
| `NEW_PD_KP` / `KD` | 4e4 / 3e5 | include/newpointing.h:11-16 | Re-run MC with final J, k, orbit |
| `BDOT_GAIN` | 2e5 | src/body.c:42-45 | Saturates above ~0.075 rad/s |
| `DETUMBLING_GYRO_THRESHOLD` | 0.0262 rad/s (1.5 deg/s) | src/body.c:32 | Raw gyro, bias included. Keep above ~2x the gyro bias |
| `DETUMBLING_MAG_THRESHOLD` | 1e-6 T/s (TODO tune) | src/body.c:33 | Tune with measured |B| and noise |
| B-dot period / quiet ticks | 10 / 2 | include/body.h:164-165 | Redundant now PVDXos stops coils every step |
| Filter update period / quiet | 100 / 95 | include/body.h:25-26 | Same |
| `INIT_P` bias | 3.05e-6 (rad/s)^2 | src/body.c:57-63 | sigma 1.7e-3 < datasheet 3-sigma 7e-3: re-check |
| `R_IN_SUN` / `R_IN_SHADOW` | mag 4e-4, sun 2.5e-3 | src/body.c:78-89 | From measured mag noise and diode cal |
| Filter fault gates | jump 0.35 rad, rate 0.3 rad/s, innovation 0.45 rad x5 | src/body.c:93-101 | Re-detumble recovery works (kick / reboot 100% overnight); 7% of wrong-map runs never recover, under investigation |
| Hard-iron cal | min 100 ticks, forget 0.998, P0 25 uT^2 | include/body.h:65-72 | R assumes |B| ~40 uT |
| Mag-gyro check | 0.05 rad/s, 25%, 3 cycles | include/body.h:190-192 | Built on the 7 mrad/s bias assumption |
| Spin-up detector | 600 cycles, 0.0105 rad/s, 3 windows | include/body.h:207-209 | Telemetry only |
| `PD_KP` / `PD_KD` / `PD_MAX_TAU` | unused | include/pd.h:6-8 | Delete with `PD_INERTIA` |
