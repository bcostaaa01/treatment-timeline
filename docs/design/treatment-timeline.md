# Design doc: treatment timeline mode

Status: written from the owner's own specification of 2026-12-20, which counts as the approval. Do not edit afterwards without asking.

1. **Goal:** a scripted mode in the existing app `app.depressionView` that plays an illustrative "treatment" scenario in the depression-like column while the healthy column keeps running unchanged as a reference.
2. **Not touched:** the network model (`+models/twoArea.m`), the engine (`+sim/`) and the existing buttons and sliders, which keep working outside the scenario.
3. **Phases (simulated time, durations editable at the top of the file):** 0 untreated (AMPA tau 2.15 ms, leak reversal -70 mV), 1 "Escitalopram 10 mg" (leak reversal ramps to its target, labelled "weeks 0-4 (time compressed)"), 2 "Dose increased to 20 mg" (a further, smaller ramp), 3 follow-up at the final value. Default 20 s each.
4. **Dose mapping:** `shift(dose) = shiftMax * dose / (dose + D50)`, so 20 mg gives less than twice the shift of 10 mg. `shiftMax` and `D50` are editable at the top.
5. **Pulses:** a dlPFC pulse about every 5 s through the existing pulse function, to show whether the dlPFC takes over and the vACC switches off.
6. **Calibration first:** `treat.calibrate` sweeps the leak reversal from -70 to -70.6 mV and back in small steps, with dlPFC pulses, and reports where the vACC leaves and re-enters its high state (hysteresis). It prints the sweep and the chosen `shiftMax`, `D50` and resulting 10 mg and 20 mg values. Targets: 10 mg partial, 20 mg across the threshold.
7. **If the model cannot do it:** when no parameter choice gives "10 mg partial, 20 mg crosses", or the untreated vACC does not stay high between pulses, say so with the measured numbers. Do not change the model to force the story.
8. **Display:** a phase timeline bar under the title with a moving cursor and the current phase label; sliders follow the scripted values and are disabled while the scenario plays; a whole-scenario rate plot (vACC and dlPFC, depression-like column) with shaded phases and lines at phase changes.
9. **Buttons:** "Play treatment scenario", plus the existing Pause and Reset. Checkbox "Record video" writes an MP4 with `VideoWriter` to `runs/` (git-ignored).
10. **State rules:** fixed seed, so a run is reproducible; Play restarts both columns from time zero; Reset leaves the scenario and returns to the manual mode; scripted values are applied between steps.
11. **Disclaimer, always visible in the window and in every video frame:** "Illustrative scenario. Dose labels are mapped to an arbitrary excitability shift chosen by hand; this model does not simulate serotonin, drug levels or real treatment response. Time is compressed. Not clinical evidence."
12. **Failure cases:** divergence or a rate above 200 spikes/s pauses the scenario and stops a recording cleanly (file closed); closing the window mid-recording closes the file and deletes the timer; a missing video codec gives a message, not a crash.
13. **Check:** run the scenario once headless to the end, save a screenshot of the final window and the first seconds of video, and compare the phase behaviour with the calibration printout.
