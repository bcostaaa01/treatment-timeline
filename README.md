# Treatment timeline: a two-area brain network in MATLAB

A MATLAB app that runs two small spiking networks side by side, a healthy one and a depression-like one, and plays an illustrative "treatment" scenario on the second.

> **Illustrative scenario. Dose labels are mapped to an arbitrary excitability shift chosen by hand; this model does not simulate serotonin, drug levels or real treatment response. Time is compressed. Not clinical evidence.**

Nothing in this repository is medical advice.

[![The app at the moment the dlPFC takes over](docs/media/treatment-timeline.png)](docs/media/treatment-timeline.mp4)

Video of the full 80-second scenario: [docs/media/treatment-timeline.mp4](docs/media/treatment-timeline.mp4)

## What it is

The model is a rebuild of the two-area network in Ramirez-Mahaluf, Roxin, Mayberg and Compte, *A Computational Model of Major Depression: the Role of Glutamate Dysfunction on Cingulo-Frontal Network Dynamics*, Cerebral Cortex, 2017.

- Two cortical areas, the ventral anterior cingulate cortex (vACC) and the dorsolateral prefrontal cortex (dlPFC).
- Each area has 800 excitatory and 200 inhibitory leaky integrate-and-fire neurons, so 2000 neurons per network.
- Each area's excitatory cells drive the other area's inhibitory cells, so the two areas suppress each other.
- Two controls from the paper: the decay time of glutamate (AMPA) in the vACC, and a small shift of the resting voltage of the vACC excitatory cells, which the paper uses as a stand-in for an SSRI acting through 5-HT1A receptors.

The paper's hypothesis is that slower glutamate clearance makes the vACC stay active when it should be quiet. This repository reproduces that behaviour of the model. It does not test whether the hypothesis is true.

## What the scenario shows

The depression-like network starts with a glutamate decay of 2.15 ms (healthy: 2.00 ms). A short input pulse to the dlPFC arrives every 5 simulated seconds.

| Phase | Simulated time | Scripted change | What the network does (seed 1) |
| --- | --- | --- | --- |
| Untreated | 0 to 20 s | none | vACC at about 47 spikes/s, dlPFC pulses fail |
| "Escitalopram 10 mg" | 20 to 40 s | resting voltage ramps from -70.00 to -70.25 mV | vACC weakens to about 41 spikes/s, pulses still fail |
| "Escitalopram 20 mg" | 40 to 60 s | ramps on to -70.42 mV | at the 45 s pulse the dlPFC takes over and the vACC goes quiet |
| Follow-up | 60 to 80 s | held | vACC at about 0.5 spikes/s |

The dose labels are decoration. The mapping from "dose" to voltage shift is a saturating curve, `shift = shiftMax * dose / (dose + D50)`, with `shiftMax` and `D50` picked by hand so that the first step is partial and the second crosses the switching point. See [Calibration](#calibration).

## Run it

Requirements: MATLAB R2026b (older releases are untested) and the Signal Processing Toolbox. The toolbox is needed once, to fetch the table of 360 brain region positions that ships with a MathWorks example. That table is not redistributed here.

```matlab
cd treatment-timeline
treat.precompute          % once, about 8 minutes: computes and stores the scenario
app.depressionView('play')
```

- **Slider under the timeline:** drag to jump to any moment.
- **Replay speed:** 1x to 20x.
- **Record video:** tick it before pressing Play to render the stored scenario to `runs/*.mp4`.
- **Reset:** back to the live manual mode, where the two sliders and the pulse buttons drive the running simulation directly.

Without a stored scenario, Play runs the simulation live, which takes about 15 minutes for the 80 simulated seconds.

To change the scenario, edit the values at the top of [`+treat/scenario.m`](+treat/scenario.m) and run `treat.precompute` again.

## Calibration

`treat.calibrate` sweeps the resting voltage and prints where the network changes state. Results for seed 1:

- **The shift alone never switches the vACC off.** Lowering the resting voltage from -70.0 to -70.6 mV only weakens it, from 48 to 28 spikes/s.
- **It takes a dlPFC pulse to switch.** How strong the vACC has to be weakened first depends on the pulse length:

  | dlPFC pulse | dlPFC first takes over at |
  | --- | --- |
  | 110 ms | -70.55 mV |
  | 130 ms | -70.45 mV |
  | 150 ms | -70.35 mV |
  | 170 to 230 ms | -70.10 to -70.15 mV |
  | 250 ms | -70.00 mV (already when untreated) |

- **Hysteresis.** Coming back up with the vACC off, it switches itself on again at about -70.25 mV.

The scenario uses 150 ms pulses, which puts the switching point at about -70.35 mV. In the stored run the switch happened at -70.29 mV. These numbers come from single runs with one random seed and vary from run to run.

## Limits

- **Model against patients.** The model switches the vACC between under 1 and about 47 spikes/s. In patients the vACC is only somewhat more active on average, measured with scans of blood flow or energy use, and patients overlap heavily with healthy people. The size of the jump is a property of this all-to-all network.
- **No serotonin, no drug.** The second control is a fixed voltage shift. There is no serotonin concentration, no drug level and no time course of treatment in the model.
- **Not fully reproduced.** Our rebuild matches the paper's main effect and its direction of rhythm changes, and misses its "mild" case: the paper reports the switch at a glutamate decay of 2.05 ms, ours needs more than that.
- **Paper table against authors' code.** Built from the paper's printed parameter table the network is silent. This rebuild uses the values of the authors' published code (ModelDB 240954) where the two differ: the external input conductances (2.068 and 1.62 nS in place of 0.21 and 0.16 nS), the inhibition onto excitatory cells and the coupling between the areas. Each such value is marked in [`+models/twoArea.m`](+models/twoArea.m).
- **Our own choices.** The position of the two areas on the brain map (HCP-MMP areas 25 and s32 for the vACC; 46, 9-46d and 9-46v for the dlPFC) and the pulse length are ours, not the paper's.

## Layout

| Folder | Content |
| --- | --- |
| `+models/` | the two-area network model |
| `+sim/` | fixed-step simulation engine |
| `+treat/` | scenario parameters, calibration sweeps, precompute |
| `+app/` | the app window |
| `+brain/` | brain map helpers and the atlas fetch |
| `+net/` | headless run helper and spectrum |
| `docs/` | design note and media |

## Sources

- Ramirez-Mahaluf JP, Roxin A, Mayberg HS, Compte A. A Computational Model of Major Depression: the Role of Glutamate Dysfunction on Cingulo-Frontal Network Dynamics. Cerebral Cortex. 2017.
- The authors' code: ModelDB entry 240954. Used as a reference for parameter values, not copied.
- Region positions: HCP-MMP atlas table from the MathWorks example "Graph Signal Processing and Brain Signal Analysis".

## Licence

MIT, see [LICENSE](LICENSE). The licence covers the code in this repository. It does not cover the paper, the authors' code or the MathWorks atlas table, none of which are included.
