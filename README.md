# FR3 Massive-MIMO RF PA Base Station (7.125–8.4 GHz)

EE-433 term project, Boğaziçi University. This is a transistor-level design of the TX power amplifier front-end for a 1024-element FR3 massive-MIMO base-station panel. It covers the system budget, device models and the 8-layer PCB, ending in Gerber files.

![PA line-up](docs/images/fig3_layout_lineup.png)

## Specification

| Item | Requirement |
|---|---|
| Band | 7.125–8.4 GHz (FR3) |
| Inputs | 256 TDD TRX ports, 0 dBm each |
| Antennas | 1024 × 50 Ω PCB antennas (circular polarisation) |
| Output power | ≥ 33 dBm Psat per path, 27 dBm per antenna |
| Supply | Single rail |
| Thickness | ≤ 8 mm including cooling |

## Architecture

```
TRX (0 dBm) ─SMPM─► QPD2018D ─► QPD2018D ─► QPD2060D ─► QPD1022 (GaN, 20 V) ─► 1:4 Wilkinson (stripline, L4)
                    GaAs die    GaAs die    GaAs die    3×3 QFN on Cu coin        └─► 4 × branch-line hybrid ─► dual-probe stacked patch (RHCP)
```

- **256 TX paths** each drive 4 elements, giving 1024 antennas. A tile is 142.8 × 142.8 mm (8 × 2 columns, 64 elements); the panel is 4 × 4 tiles.
- **Beam steering** is digital in the TRX. Every path from the TRX to an antenna has equal length (52.673 mm Wilkinson branch), so the TRX sets each path's delay or phase.
- **8-layer stack** (sequential lamination, buried and blind vias):

| Layer | Function |
|---|---|
| L1 | Parasitic patch |
| L2 | Driven patch |
| L3 | GND |
| L4 | Stripline CP feed + Ohmega-Ply embedded resistors |
| L5 | GND |
| L6 | +20 V plane + routed bias |
| L7 | GND |
| L8 | PA microstrip (RO4350B 0.254 mm) |

- **Cooling:** a bridge Cu coin under each device to a 3.45 mm cold plate. Total thickness is 4.44 mm PCB + 0.04 mm TIM + 3.45 mm cold plate = **7.93 mm**.

![Column layers](docs/images/fig5_column_layers.png)

## Key results (simulated)

| Metric | Value |
|---|---|
| Power per antenna | 30.43–31.08 dBm (spec 27 dBm) |
| Power per path | 36.45–37.10 dBm (spec ≥ 33 dBm) |
| PA PAE (QPD1022) | 54.5–56.0 % |
| Path PAE (whole line-up) | 40.2–41.8 % |
| ACLR with DPD (400 MHz OFDM) | −53.6 to −51.8 dBc |
| EVM | 1.6 % |
| OFDM average PAE | 19.8–20.1 % |
| DC bus | 3.18 kW, 159 A at 20 V |
| Tj (max) | 100 °C, 3.5 L/min coolant |
| KiCad DRC (one tile) | 0 violations, 0 unconnected |
| Estimated BOM + PCB cost | ≈ $27.2k for the panel |

## Repository layout

```
simulation/   Python models and design flow (HB, load-pull, matching, cascade, linearity, FDTD antenna, layout, KiCad generator)
kicad/        KiCad 8-layer tile (.kicad_pcb/.kicad_pro), DRC report, Gerber + drill zip, 3D renders
ltspice/      Independent LTspice cross-check netlists (PA S-param, large-signal, Wilkinson, branch-line) and results
report/       LaTeX source (report.tex + figures/) and compiled PDF
docs/images/  Figures used in this README
```

## Design flow (`simulation/`)

Requirements: Python ≥ 3.10, `pip install -r requirements.txt`. All scripts run from inside `simulation/` and read and write files in that folder.

| Step | Script(s) | Output |
|---|---|---|
| 1. Device models | `calib_qpd1022.py`, `calib_qpd2018d.py` | Angelov GaN/GaAs models fitted to the Qorvo datasheets (`qpd1022_fit.json`, …) |
| 2. Harmonic balance core | `gan_hb.py`, `networks.py` | 7-harmonic HB, ABCD/S-parameter and microstrip library |
| 3. Load-pull + matching | `run_pa_q.py 20`, `run_driver.py`, `run_d3.py`, `refit_omn_geo.py` | `pcb_pa_q.json`, `pcb_driver.json`, `pcb_d3.json` |
| 4. Line-up cascade | `chain4.py` | `chain4.json` (power, gain, PAE per frequency) |
| 5. Linearity | `lin4.py`, `ofdm_lin.py` | `lin4_results.json` (ACLR / EVM, CFR + LUT DPD) |
| 6. System budget | `system4.py` | `system4.json` (DC power, thermal, cost, BOM) |
| 7. Antenna | `fdtd.py`, `ant_opt.py`, `ant_final.py`, `ant_post.py` | Stacked patch S11, axial ratio, patterns |
| 8. CP feed / delay | `wilkinson.py`, `stripline.py`, `cp_feed_sl.py`, `delay_cp.py` | 1:4 Wilkinson + branch-line hybrid, equal-delay check |
| 9. Layout | `layout_hybrid.py`, `layout_l8.py`, `layout_l4.py`, `fig_layout8.py` | Scaled layout figures, DRC-checked geometry |
| 10. KiCad board | `kicad_gen.py`, `../kicad/write_pro.py` | `kicad/ee433_tile.kicad_pcb` / `.kicad_pro` |
| 11. LTspice cross-check | `gen_ltspice.py` | `ltspice/*.net` |
| 12. Report | `gen_report4.py` | `report4_sections.json` |

To rebuild the KiCad board from scratch:

```bash
cd simulation
mkdir -p kicad
python kicad_gen.py          # writes kicad/ee433_tile.kicad_pcb
python ../kicad/write_pro.py # writes kicad/ee433_tile.kicad_pro (design rules)
```

Open the board in KiCad 8 or later, press **B** to refill zones, then run DRC.

## PCB

![Antenna side](docs/images/render_3D_top_antenna_side.png)
![PA side](docs/images/render_3D_bottom_PA_side.png)

`kicad/ee433_tile_gerber_drill.zip` contains 17 Gerber layers, Excellon drill files (through, buried L2–L4 / L3–L4, blind L8–L4 / L8–L6 / L8–L7) and the job file for one tile.

## LTspice cross-check

The netlists in `ltspice/` re-check the Python results using ideal (lossless) lines:

- **PA stage, small signal:** S21 10.0 / 10.1 / 10.5 dB and S11 −10.6 / −9.6 / −15.8 dB at 7.125 / 7.76 / 8.4 GHz.
- **PA stage, large signal at 27.6 dBm in:** 37.31 dBm out, 9.71 dB gain, 50.3 % PAE, Vds peak 37.4 V.

Details are in `ltspice/LTspice_dogrulama_sonuclari.md`.

## Known limitations

- The tile controller (bias sequencing, monitoring) is not drawn; the layout stops at the bias interface pads.
- The antenna was optimised in FDTD on 1.524 mm, but the board stack uses 1.626 mm. The patch should be re-tuned in a full-wave EM solver (e.g. HFSS).
- The 1 kΩ resistive gate feed on the final driver and the stripline discontinuities have not been re-simulated.
- No EMI / radiated-emission analysis has been done.
- Transistor models are fitted to published datasheet data, not to measurements.

## Tools

Python (NumPy, SciPy, Matplotlib), KiCad 10, LTspice, XeLaTeX.
