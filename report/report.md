# EE-433 Term Project — FR3 GaN PA System for a 256T / 1024-Antenna Massive-MIMO Base Station

Dec 11, 2026 · @Ali Altuğ Uysal

## 1. Executive summary

Every TX path uses only transistors sold by DigiKey: Qorvo QPD2018D ×2 → QPD2060D → **QPD1022** (packaged GaN, 3 × 3 mm QFN). Each path delivers 36.5–37.1 dBm, which is 30.4–31.1 dBm per antenna (spec: 33 / 27 dBm), across 7.125–8.4 GHz from the 0 dBm transceiver input. Replacing the bare-die TGF2933 with the QPD1022 cuts the panel cost from ≈ $30 k to ≈ $27.2 k, raises path efficiency and lowers the junction temperature from 176 °C to 100 °C.

| Item | Specification | This design (simulated with datasheet-calibrated models) |
| --- | --- | --- |
| Band | 7.125–8.4 GHz | 7.125–8.4 GHz, one fixed design |
| Psat per path / per antenna | ≥ 33 / ≥ 27 dBm | 36.5–37.1 / 30.4–31.1 dBm |
| Transistors (all DigiKey) | any technology | QPD1022 GaN-on-SiC 0.25 µm in 3 × 3 mm QFN (final); QPD2060D + 2 × QPD2018D GaAs pHEMT 0.25 µm dies (drivers) |
| PA stage PAE (QPD1022) at operating point | — | 54.5–56.0 % |
| Whole-path PAE incl. drivers, divider, via, 8 V buck | — | 40.6 % band average (40.2–41.8 % without the buck loss) |
| Linearity, 400 MHz OFDM 256-QAM, full power | — | CFR + calibrated DPD: ACLR −53.6 to −51.8 dBc, EVM 1.6 % |
| Stability | unconditional | μ > 1.005 from 0.1 to 40 GHz for every stage (PA stage 1.005) |
| Peak drain voltage | no breakdown | 40.6 V vs. 100 V BV\_DG (QPD1022) |
| Supply | single rail | 20 V bus; local 8 V buck and −5 V charge pump per tile |
| Thickness incl. cooling | ≤ 8 mm | 7.93 mm (8-layer PCB 4.44 + TIM 0.04 + cold plate 3.45) |
| Panel size | minimise | 581 × 581 mm |
| Worst-case junction temperature | — | 100 °C (CW, 45 °C coolant; the datasheet ratings are given at 160 °C channel) |
| Parts cost | minimise | ≈ $27,199 per panel, down from ≈ $30,000 (DigiKey 100-piece prices; Sections 10 and 13) |
| PCB layout | to the final PCB | KiCad 10 tile, 8 Cu layers, DRC 0 violations / 0 unconnected, Gerber + drill files (Section 8) |

**Antenna.** Each element is an FDTD-designed dual-probe stacked patch with a branch-line hybrid for RHCP. With the stripline feed of the final board it gives input S11 ≤ −15 dB, axial ratio ≤ 1.43 dB and cross-pol ≤ −18.4 dBic over the band (Section 11). Equal path delay and the 90° feed are explained in Section 12.

**Layout (this revision).** The board is drawn to the final PCB in KiCad 10: an 8-layer, sequentially laminated stack with the CP feed as stripline on L4 and the PA line-up as microstrip on L8 (Section 8). One 142.8 mm tile (64 elements, 16 TX paths) passes KiCad DRC with 0 violations and 0 unconnected items, and Gerber/drill files are exported. The four feed paths of every column are 52.673 mm each. LTspice reproduces the Python results for the PA stage and the passive networks (Section 15).

**What changed in the cost-reduction revision.** The final transistor was the TGF2933 bare die ($50.18). It is now the Qorvo QPD1022 in a plastic 3 × 3 mm QFN ($29.38 at 100 pcs). The QFN is reflow-soldered like any SMT part, so 256 AuSn die attaches and their wire bonds disappear. Packaged driver MMICs were also priced; every one cost more per path than the two QPD2018D + QPD2060D dies ($29.59), so the drivers stay (Section 10).

## 2. Real transistors and architecture

The TX path uses one packaged GaN transistor and three bare-die GaAs transistors, all from Qorvo and listed by DigiKey. The GaAs dies are mounted chip-and-wire on copper coins; the QPD1022 QFN is soldered with its paddle on a coin. All matching is microstrip on the RO4350B layer.

| Role | Part (DigiKey no.) | Technology | Key datasheet values | Price, 100 pc |
| --- | --- | --- | --- | --- |
| Final PA (1 per path) | [QPD1022SR](https://www.qorvo.com/products/p/QPD1022) (2312-QPD1022SRCT-ND) | GaN-on-SiC 0.25 µm, DC–12 GHz, 16-pin 3 × 3 × 0.85 mm QFN | 10 W P3dB; 40.0 dBm, 45 % PAE, 12.2 dB linear gain at 9 GHz, 32 V, 50 mA; VD 12–40 V; BV\_DG 100 V; θJC 6.2 °C/W | $29.38 |
| Driver 3 | QPD2060D (2312-QPD2060D-ND) | GaAs pHEMT 0.25 µm, 600 µm | P1dB 28 dBm, 12 dB, 55 % PAE at 12 GHz; 8 V, 97 mA | $11.21 |
| Drivers 1 and 2 | QPD2018D (2312-QPD2018D-ND) | GaAs pHEMT 0.25 µm, 180 µm | P1dB 22 dBm, 14 dB, 55 % PAE at 12 GHz; 8 V, 29 mA | $9.19 |

**Signal path per TRX input:** 3 dB pad → QPD2018D → QPD2018D → QPD2060D → QPD1022 (20 V, IDQ 50 mA) → 2-level 1:4 Wilkinson on RO4350B → 4 stacked patches (one vertical column).

**Why the QPD1022.** It is the cheapest GaN transistor on DigiKey rated to 12 GHz with enough power for one path. The alternatives priced were the MACOM CGHV1F006S (8 W DFN, ≈ €57 at 100 pcs) and the TGF2933 die ($50.18). Its QFN removes the eutectic die attach, the CuMo carrier and the gate/drain bond wires of the final stage.

**Why one PA per path, not per antenna.** Each antenna needs only ≈ 0.5 W, and no GaN transistor that small is in production for X-band. One 10 W QPD1022 per path, backed to 20 V so it saturates near 38 dBm, is cheaper and more efficient than four larger parts. The divider loss after it is 6.7 dB (0.7 dB above ideal).

**Why 20 V.** The datasheet allows 12–40 V. Load-pull with the calibrated model at 7.76 GHz gave 66.5 % PAE at 36.5 dBm output for 20 V, against 63.5 % (24 V), 60.6 % (28 V) and 54.4 % (32 V). At 20 V the device saturates just above the needed power instead of running 4 dB backed off. It also keeps the 20 V bus of the earlier design unchanged. The calibration data are at 32 V only, so the 20 V results rely on the model's voltage scaling (Section 14).

**Antenna arrangement.** The panel keeps 1024 elements on a 32 × 32 grid at 17.85 mm (λ/2 at 8.4 GHz), so azimuth digital beam-steering has no grating lobes in the band.

**Sub-array choice.** Each TRX input feeds a fixed 1×4 vertical column. This matches commercial macro massive-MIMO radios (64T64R units use 1×3 vertical sub-arrays). It gives full digital beamforming in azimuth over 32 columns and a fixed electrical down-tilt in elevation, set by feed-line lengths. Elevation scan is limited to a few degrees, because the sub-array rows are 71.4 mm (2λ) apart.

## 3. Transistor models calibrated to the Qorvo datasheets

The QPD1022 model reproduces Qorvo's measured load-pull P3dB within −0.3 to +0.6 dB, PAE within −3.9 to +5.6 points and gain at P3dB within −2.2 to +1.3 dB at all 8 published points from 4 to 10 GHz.

**What "real model" means here.** Qorvo's official nonlinear models are Modelithics libraries (HMT-QOR-QPD1022-001). They are encrypted and run only in licensed ADS, Microwave Office or Cadence, so no open-source simulator can load them. The open-source flow therefore fits an Angelov large-signal model to the manufacturer's own published measurements and simulates under the same conditions the datasheet used.

**QPD1022 fit procedure.** The datasheet ([Rev. H, Dec 2025](https://www.mouser.lt/datasheet/3/1081/1/QPD1022_Data_Sheet.pdf)) gives pulsed load-pull at 32 V, IDQ = 50 mA, referenced to the package leads, with 3 dB compression counted from peak gain. Harmonic balance is run with exactly those conditions and the tabulated Zs(f₀) and ZL at 4, 6, 9 and 10 GHz, power- and efficiency-tuned. The fit targets are P3dB, PAE3dB and G3dB (24 numbers).

- **The package is part of the model.** Internal wires and lead frame are Lg, Ld (series) and Cpg, Cpd (shunt at the leads); common source Rs + jωLs couples the gate and drain loops.
- **Starting point from the impedances.** Before any harmonic balance, Cds, Ld, Cpd and Rd were fitted so that all eight datasheet ZL values transform to a real load at the current source (≈ 34 Ω power-tuned, ≈ 58 Ω efficiency-tuned). The same was done on the input with Zs. This explains why ZL turns capacitive above 8 GHz: Ld resonates with the output capacitance.
- **Refinement.** 20 parameters are then refined by Nelder–Mead and coordinate search.

| Point (32 V, 50 mA) | P3dB datasheet / model (dBm) | PAE datasheet / model (%) | G3dB datasheet / model (dB) |
| --- | --- | --- | --- |
| 4 GHz, power-tuned | 40.3 / 40.9 | 57.0 / 61.3 | 16.7 / 17.4 |
| 4 GHz, eff.-tuned | 38.3 / 38.2 | 69.4 / 66.9 | 18.3 / 17.7 |
| 6 GHz, power-tuned | 40.4 / 40.5 | 54.5 / 51.9 | 13.1 / 12.5 |
| 6 GHz, eff.-tuned | 39.4 / 39.7 | 61.2 / 58.0 | 13.9 / 11.7 |
| 9 GHz, power-tuned | 40.0 / 39.9 | 45.0 / 41.1 | 9.2 / 8.9 |
| 9 GHz, eff.-tuned | 39.4 / 39.5 | 50.3 / 48.7 | 9.9 / 10.0 |
| 10 GHz, power-tuned | 39.9 / 40.0 | 40.0 / 45.6 | 7.7 / 9.0 |
| 10 GHz, eff.-tuned | 38.7 / 38.4 | 46.3 / 47.0 | 8.9 / 8.9 |

&#91;image: QPD1022 calibration\]

*Figure 3.1 — QPD1022: Qorvo datasheet load-pull measurements vs. calibrated model, simulated at the same source/load impedances (package leads).*

**Fitted QPD1022 parameters.** Effective periphery 1.90 mm, Ipk 0.37 A/mm, P1 0.91 V⁻¹, α 0.51 V⁻¹, Cgs 0.60–1.48 pF/mm, Cds 0.56 pF/mm, Rg 1.51 Ω. Package: Lg 494 pH, Ld 286 pH, Ls 16 pH, Cpd 0.63 pF. The datasheet has no DC curves, so the model's pinch-off is a free fitting variable: its gate voltage at 50 mA (−7.4 V) is not physical, while the real part needs −2.8 V typical. In hardware the gate DAC sets IDQ = 50 mA in closed loop, so only the current matters to the RF results.

**Solver fix found during this revision.** The harmonic-balance solver had treated Rs + jωLs separately in the gate and drain loops, without the shared-current coupling. For the earlier dies (Ls ≈ 6–8 pH) this changed nothing: the TGF2933 calibration cost is identical. For the packaged QPD1022 it made HB gain 1.5 dB higher than the S-parameter gain, so the coupling was added and the QPD1022 was recalibrated with it. HB and S-parameter gain now agree within 0.1 dB.

**QPD2018D and QPD2060D.** Qorvo publishes only headline values for these dies. A 0.25 µm GaAs pHEMT Angelov model with 5 free parameters was fitted to the QPD2018D values (12 GHz, 8 V, 29 mA). The model gives P1dB 22.3 dBm (datasheet 22), gain 14.3 dB (14) and PAE 50 % (55). The QPD2060D is the same process at 600 µm, so the same per-mm model is scaled by 600/180. The scaled model gives P1dB 27.8 dBm (28), gain 12.8 dB (12) and PAE 47.6 % (55), at 97 mA.

With a university ADS licence, the Modelithics models (HMT-QOR-QPD1022-001, HMT-QOR-QPD2018D-001, HMT-QOR-QPD2060D-001) can cross-check these results.

## 4. Stage design on RO4350B

The QPD1022 stage gives 37.7–38.2 dBm P1dB and 38.0–38.4 dBm P3dB across the band. Its output network on RO4350B costs only 0.13–0.16 dB.

**Flow per stage.** Every stage goes through the same five steps:

1. Load-pull at 7.125, 7.76 and 8.4 GHz using the calibrated model. The source is conjugate-matched and 2f₀ is shorted, because the drain-bias line will provide that short.
2. Fit the microstrip output network to the best-PAE impedance that still meets the power target (P3dB ≥ 38 dBm for the QPD1022).
3. Optimise the input network and RC stabilisation for flat gain and S11 < −10 dB, with μ > 1.03 required from 0.05 to 40 GHz.
4. Run harmonic balance (7 harmonics) with every network's real impedance at every harmonic.
5. Include the parasitics throughout: GaAs bond wires (2 × 0.7 mil Au, ≈ 0.30 nH), the QFN lead-to-pad step (0.05 nH) and the chip-capacitor Q (120).

**Topology (all stages).**

- **Input side:** DC block → series line → open stub → series line → λ/4 gate-bias line (70 Ω, 50 Ω at the cold end) → series R0 + (Rp ‖ Cp) stabiliser → bond wire or QFN lead → transistor. On the board the QPD2060D gate is fed through a 1 kΩ 0402 resistor at the gate node instead of the λ/4 line, because the line did not fit at the bottom of the column; the gate draws only µA, and the 1 kΩ shunt costs < 0.1 dB (estimate, not re-simulated).
- **Output side:** transistor → bond wire or QFN lead → near-λ/4 drain-bias line (60 Ω) to 20 pF + via → series line → open stub → series line → DC block. The drain-bias line also short-circuits 2f₀ at the drain.

| Stage | Load-pull optimum at the leads (7.1 / 7.8 / 8.4 GHz) | OMN loss | Stage gain in band (S21) | μ min (0.1–40 GHz) |
| --- | --- | --- | --- | --- |
| QPD1022, 20 V, 50 mA | 6.5+2.5j / 6.5-0.5j / 6.5-3.5j Ω | 0.13–0.16 dB | 9.7–10.1 dB | 1.005 |
| QPD2060D, 8 V, 97 mA | 33+j18 Ω (all three) | 0.09–0.10 dB | 9.6–10.8 dB | 1.009 |
| QPD2018D, 8 V, 29 mA | 110+j70 / 100+j70 / 100+j70 Ω | 0.19–0.22 dB | 10.3–12.2 dB | 1.006 |

The QPD1022 optimum is only ≈ 6–7 Ω because the package capacitance and lead inductance sit between the 34 Ω intrinsic load and the board. The first output element is therefore a wide 10 Ω line (4.39 × 3.03 mm) at the drain lead. In layout, the first fit put a 4.4 mm-wide stub only 0.12 mm from the package, on top of the QFN's side pins. The output network was refitted with the rule that the stub must clear those pins: the 10 Ω line grows to 52° and the stub becomes a narrow 66.5 Ω, 50.5° line. The match, the 2f₀ short and the PAE stayed the same (54.5–56.0 % stage PAE at 27.6 dBm drive).

&#91;image: Stability\]

*Figure 4.1 — μ of each stage with its real networks, 0.05–40 GHz.*

Below 0.1 GHz the DC-blocking capacitors isolate each stage (|S21| → 0), and μ approaches 1 from below (minimum 0.993). This is not a gain condition, so it carries no oscillation risk.

**QPD1022 HB results with the real networks**

| f (GHz) | Gss (dB) | P1dB (dBm) | P3dB (dBm) | PAE @ P3dB (%) | Peak PAE (%) |
| --- | --- | --- | --- | --- | --- |
| 7.125 | 9.8 | 38.2 | 38.4 | 44.7 | 57.4 |
| 7.380 | 10.0 | 38.2 | 38.4 | 46.3 | 57.8 |
| 7.635 | 9.9 | 38.2 | 38.4 | 46.5 | 56.7 |
| 7.890 | 10.0 | 38.1 | 38.3 | 46.0 | 57.1 |
| 8.145 | 10.2 | 37.9 | 38.2 | 47.0 | 57.0 |
| 8.400 | 10.1 | 37.7 | 38.0 | 46.1 | 56.2 |

&#91;image: QPD1022 stage HB\]

*Figure 4.2 — QPD1022 stage: Pout and gain, PAE and AM-PM at six frequencies.*

The drain swing peaks at 40.6 V, far inside the 100 V BV\_DG. At the low 50 mA quiescent current the gain rises by up to 1.5 dB before compression (class-AB gain expansion); DPD removes this (Section 6).

**Physical layout of the QPD1022 networks (from the optimised values).**

| Element | Z (Ω) | Electrical length | Width × length (mm) |
| --- | --- | --- | --- |
| IMN TL1 | 13.0 | 107° | 3.26 × 6.28 |
| IMN open stub | 10.0 | 60° | 4.39 × 3.48 |
| IMN TL2 | 12.1 | 45° | 3.54 × 2.62 |
| drain bias λ/4 (2f0 short) | 60.0 | 89° | 0.41 × 5.68 |
| OMN TL1 | 10.0 | 52° | 4.39 × 3.03 |
| OMN open stub | 66.5 | 50° | 0.34 × 3.26 |
| OMN TL2 | 26.2 | 95° | 1.40 × 5.78 |
| Stabiliser | 300 Ω ‖ 0.96 pF (no series R) | — | 0402 thin-film R, C0G C |

&#91;image: Line-up layout\]

*Figure 4.3 — The four stages drawn straight and to scale on RO4350B from the optimised line widths and lengths (GaAs dies on Cu coins with bond wires; QPD1022 QFN on its bridge coin; λ/4 bias lines; stabilisers).*

The complete 4-stage line-up is ≈ 95 mm long when drawn straight. On the board it is folded inside the 17.85 × 71.4 mm column, keeping every line's width and centre-line length (Figure 8.3).

## 5. Lineup and power budget (0 dBm TRX → antenna)

With a 3 dB input pad, the chain drives the QPD1022 into saturation and puts 30.4–31.1 dBm on every antenna. That is 3.4–4.1 dB above the 27 dBm requirement. Every stage is a harmonic-balance result with its real networks; interstage mismatch comes from each stage's S11.

| f (GHz) | D1 out (dBm) | QPD2060D out (dBm) | QPD1022 in (dBm) | QPD1022 out (dBm) | Compression (dB, − = expansion) | Wilkinson (dB) | Per antenna (dBm) | Per path (dBm) | QPD1022 PAE (%) | Path PAE (%) | Driver / PA DC (W) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 7.125 | 12.73 | 28.23 | 27.93 | 38.05 | -0.3 | -6.81 | 31.08 | 37.10 | 56.0 | 41.8 | 1.97 / 10.28 |
| 7.380 | 12.53 | 28.38 | 28.09 | 38.05 | +0.0 | -6.84 | 31.05 | 37.07 | 55.9 | 41.6 | 1.99 / 10.25 |
| 7.635 | 12.18 | 28.56 | 28.14 | 37.95 | +0.1 | -6.86 | 30.93 | 36.95 | 55.3 | 41.2 | 1.93 / 10.11 |
| 7.890 | 11.73 | 28.59 | 28.20 | 37.91 | +0.3 | -6.88 | 30.87 | 36.89 | 55.1 | 41.2 | 1.84 / 10.02 |
| 8.145 | 11.17 | 28.37 | 28.24 | 37.83 | +0.6 | -6.90 | 30.77 | 36.79 | 54.5 | 40.8 | 1.78 / 9.91 |
| 8.400 | 10.49 | 27.81 | 27.74 | 37.52 | +0.3 | -6.93 | 30.43 | 36.45 | 54.6 | 40.2 | 1.72 / 9.26 |

&#91;image: Path output and efficiency\]

*Figure 5.1 — Output per antenna and per path at 0 dBm TRX input; QPD1022 and whole-path PAE.*

"Per antenna" subtracts the stripline Wilkinson-plus-feed loss (52.673 mm on L4, column "Wilkinson") and 0.16 dB for the PA-output and probe vias. "Path PAE" counts the radiated power of all four antennas against the driver and PA DC power. The QPD2060D delivers 27.8–28.6 dBm, enough to saturate the QPD1022 everywhere; the weakest point is the 8.4 GHz band edge, which still gives 30.4 dBm per antenna.

&#91;image: Wilkinson\]

*Figure 5.2 — Two-level 1:4 Wilkinson circuit (S-parameters of the ideal network: S11 < −22.7 dB, isolation > 27 dB). On the board it is stripline on L4 between the L3 and L5 grounds: 70.7 Ω λ/4 arms 0.144 × 5.08 mm, 50 Ω lines 0.290 mm, Ohmega-Ply 100 Ω resistors. Each branch is 52.673 mm, which costs 0.79–0.91 dB on top of the 6.02 dB split (0.15–0.17 dB/cm).*

**Choosing the pad.** The 3 dB pad of the previous design was kept: the driver chain is unchanged and the QPD1022 needs the same ≈ 28 dBm drive as the TGF2933. The surplus above 27 dBm per antenna is kept because backing off a class-AB stage costs more DC than it saves.

## 6. Linearity at full power

At full power (OFDM peaks at the path's P3dB, 29.3–29.8 dBm average at the QPD1022 output), CFR plus a calibrated DPD gives ACLR −53.6 to −51.8 dBc and EVM 1.6 % at all three test frequencies. Without DPD the path reaches only −32 to −30 dBc, mainly because of the QPD1022's class-AB gain expansion.

The test signal is a 400 MHz NR-like carrier: 120 kHz SCS, 3168 subcarriers, 256-QAM. CFR is iterative clip-and-filter, which brings PAPR from 10.4 to 8.2 dB at a cost of 1.55 % EVM. The model is the AM-AM/AM-PM of the whole 4-stage path from harmonic balance, so driver compression is included.

Two DPD cases are reported:

- **Calibrated DPD:** identified at the operating frequency, 64-entry LUT, with 0.03 dB / 0.3° measurement noise.
- **Off-frequency DPD:** a stress case, identified on the HB curve 255 MHz away, to show what in-channel frequency dependence would cost.

| f (GHz) | Case | Pavg out (dBm) | ACLR (dBc) | EVM (%) | PAE with OFDM (%) |
| --- | --- | --- | --- | --- | --- |
| 7.125 | PA path only | 32.0 | -29.7 | 5.50 | 28.0 |
| 7.125 | CFR + calibrated DPD | 29.7 | -53.0 | 1.57 | 20.1 |
| 7.125 | CFR + off-frequency DPD | 30.1 | -48.0 | 1.84 | 21.1 |
| 7.635 | PA path only | 31.6 | -30.5 | 5.12 | 26.9 |
| 7.635 | CFR + calibrated DPD | 29.6 | -51.8 | 1.58 | 20.0 |
| 7.635 | CFR + off-frequency DPD | 30.7 | -39.8 | 2.94 | 23.3 |
| 8.400 | PA path only | 30.9 | -31.8 | 4.43 | 25.6 |
| 8.400 | CFR + calibrated DPD | 29.3 | -53.6 | 1.58 | 19.8 |
| 8.400 | CFR + off-frequency DPD | 26.7 | -36.9 | 1.88 | 13.1 |

&#91;image: Linearity\]

*Figure 6.1 — ACLR, EVM and PAE vs average output for the real-part path.*

&#91;image: Spectrum\]

*Figure 6.2 — Output spectrum at the full-power point, 7.635 GHz.*

With calibrated DPD the OFDM PAE of the PA path is 19.8–20.1 %, against 13–16 % with the TGF2933. The gain expansion makes the uncorrected path worse than before, so per-frequency DPD calibration is required, as in any commercial massive-MIMO radio.

## 7. Power efficiency

The whole TX path averages 40.6 % PAE across the band at full power, counting the 92 %-efficient 20→8 V buck that feeds the GaAs drivers (TGF2933 version: 34.9 %). The QPD1022 stage alone reaches 54.5–56.0 %. In the worst case the panel draws 3.18 kW from the 20 V bus (159 A) and radiates 1.31 kW.

| Where the power goes | Effect | Note |
| --- | --- | --- |
| Divider after the PA | 0.79–0.91 dB above the ideal 6.02 dB (≈ 18 % of RF) | 52.7 mm of stripline per branch; the price of one PA per four 0.5 W antennas and of keeping L1–L4 free of parts |
| Driver chain (2 × QPD2018D + QPD2060D) | 1.7–2.0 W of ≈ 11–12 W per path (≈ 16 %) | QPD2060D runs near P1dB to saturate the QPD1022 |
| QPD1022 output network | 0.13–0.16 dB | Microstrip on RO4350B, Q ≈ 120 chip capacitors |
| Model accuracy, 4–10 GHz | PAE within −3.9 to +5.6 points of the datasheet | See Section 3 |

With 8 dB-PAPR OFDM the class-AB path averages 19.8–20.1 % PAE (Section 6). A Doherty pair (two QPD1022 per path, +$29) would be the next efficiency step.

In TDD receive slots, each tile's PA drain supply is switched off by a P-MOSFET in under 1 µs.

## 8. PCB layout, stack-up, supply and ground

The panel is 16 identical 142.8 × 142.8 mm tiles (4 × 4). One tile is laid out to the final PCB in KiCad 10: 8 copper layers, 64 elements, 16 TX paths. KiCad's DRC reports 0 violations and 0 unconnected items, and Gerber X2 plus drill files are exported. Each tile is 8 × 2 identical 17.85 × 71.4 mm columns; a column holds one TX path and its four elements. All columns are translated copies, never rotated or mirrored, so every path has the same lengths and delays.

&#91;image: Panel\]

*Figure 8.1 — Panel: 4 × 4 tiles, 1024 stacked patches, 581 × 581 mm.*

**Stack-up.** The CP feed moved from the microstrip layer to its own stripline layer (L4). There was not enough room on one layer for the PA line-up, the Wilkinson and four hybrids per column, and stripline does not radiate into the antenna. The PCB is 4.44 mm; with 0.04 mm PTM7950 and a 3.45 mm cold plate the stack is 7.93 mm (limit 8.0 mm).

| Layer (KiCad) | Copper | Dielectric below | Function |
| --- | --- | --- | --- |
| L1 (F.Cu) | 18 µm | RO4730G3 1.524 + RO4450F 0.102 mm | Parasitic patches 9.0 mm |
| L2 (In1) | 18 µm | RO4730G3 1.524 + RO4450F 0.102 mm | Driven patches 9.0 mm, probe-fed |
| L3 (In2) | 18 µm | RO4350B 0.254 mm | GND: antenna ground and upper stripline ground |
| L4 (In3) | 18 µm | RO4450F 0.102 + RO4350B 0.168 mm | Stripline: 1:4 Wilkinson, 4 branch-line hybrids, probe matches; Ohmega-Ply 50 Ω/sq resistors |
| L5 (In4) | 35 µm | FR-4 0.10 mm | GND: lower stripline ground |
| L6 (In5) | 35 µm | FR-4 0.10 mm | +20 V plane; routed gate-bias and +8 V lines |
| L7 (In6) | 35 µm | RO4350B 0.254 mm | GND: microstrip reference |
| L8 (B.Cu) | 35 µm | — | Microstrip PA line-up, GaAs dies, QPD1022 QFN, bridge-coin bosses, SMPM input, power terminals |

&#91;image: 8-layer stack-up\]

*Figure 8.2 — 8-layer stack-up with the via types; layer heights not to scale.*

**Build sequence.** (1) Laminate the L2–L4 sub-stack, pattern the Ohmega-Ply resistors on L4, drill and plate the buried probe vias (L2–L4) and the iso-port ground vias (L3–L4). (2) Final lamination adds the L1 core on top and the L5–L8 build-up below, with the copper bridge coins embedded in L5–L8. (3) Drill blind vias from L8: to L7 (GND), to L6 (bias, +20 V) and controlled-depth to L4 (PA output). (4) Drill and plate the through stitching vias, then ENIG.

| Via type (per tile) | Layers | Drill / pad (mm) | Count |
| --- | --- | --- | --- |
| Probe feed | L2–L4, buried | 0.25 / 0.50 | 128 |
| Hybrid iso-port ground | L3–L4, buried | 0.20 / 0.45 | 64 |
| PA output to the Wilkinson | L8–L4, blind | 0.30 / 0.60 | 16 |
| Bias and +20 V feeds | L8–L6, blind | 0.20 / 0.45 | 272 |
| Ground | L8–L7, blind | 0.20 / 0.45 | 368 |
| Ground stitching | L1–L8, through | 0.30 / 0.60 | 1,176 |

**Column layout.** On L8 the signal enters at the SMPM jack (top right), passes the 3 dB pad and D1, runs down a 50 Ω line to D2 and D3 at the bottom, turns, and climbs through the QPD1022 to the blind via that drops it to L4. Every matching line keeps its synthesised width and centre-line length (90° corners). On L4 the via feeds the 1:4 Wilkinson; each of the four branches to a hybrid is 52.673 mm long, checked from the drawn geometry. Each hybrid is rotated 45° so its two 80 Ω match lines run straight to the x and y probes.

&#91;image: One column, L4 / L8 / L6\]

*Figure 8.3 — One column drawn from the layout data: L4 stripline feed, L8 PA line-up, L6 bias routing. Vias are circles; the patches are dashed.*

&#91;image: Tile, antenna side\]

*Figure 8.4 — KiCad 3D view of the tile, antenna side (L1).*

&#91;image: Tile, PA side\]

*Figure 8.5 — KiCad 3D view of the tile, PA side (L8): 16 PA line-ups, bias interface pads, power terminals.*

**Supply.** One 20 V rail feeds the panel through a PSU → Cu header bar → four column bars → 16 tiles. Each tile takes its 9.9 A (CW worst case) through four Würth REDCUBE SMT +20 V terminals and four GND terminals on L8, each with 16 blind vias into the L6 plane or the L7 ground. The total DC drop is 19 mV (0.1 % of 20 V). L6 is a +20 V plane that reaches every PA drain-bias via. The GaAs drivers run from +8 V: each tile row has its own 0.9 mm +8 V bus on L6, fed by one TI LMR33640 buck (2 A per row).

&#91;image: 20 V distribution\]

*Figure 8.6 — 20 V tree on the back of the cold plate.*

**Gate bias.** Each column routes its four gate lines (D1, D2, D3, PA) and +8 V on L6 to a six-pad interface row on L8 (1.27 mm pitch, in the free area beside the line-up). The tile bias controller (8 × TI AFE20408, 2 × LMR33640, ADP5600, drain P-MOSFETs) connects to these pads. Its own placement and local routing are not yet drawn in the tile file; that is the one block still outside the delivered layout.

**Ground.** L3, L5 and L7 are solid planes. 1,176 through vias per tile stitch them along every cell border (≥ 1 mm pitch), which also fences each element's substrate against parallel-plate modes. Every ground pad on L8 has at least one blind via to L7, and every hybrid's isolation resistor ends on a buried via to L3. DC return current runs in its own 0 V bars back to the PSU, never through the cold plate.

**Bias sequencing (depletion-mode GaN and GaAs).** A DAC sets each gate voltage (QPD1022 ≈ −2.8 V typical, regulated in closed loop to IDQ = 50 mA). The supervisor applies the negative gate bias first, then turns the drain on through the P-MOSFET; shutdown runs in reverse. Losing −5 V opens the drain switch in hardware.

**Design rules used in KiCad.** Clearance 0.15 mm, minimum track 0.1 mm, via 0.40 / 0.20 mm minimum, hole-to-hole 0.25 mm, copper-to-edge 0.2 mm. The generator also checks every layer itself (exact segment, rectangle and circle distances) before writing the file.

**One deviation to close before fabrication.** The bondply adds 0.102 mm to each antenna layer (1.626 mm instead of the 1.524 mm used in the FDTD model). This lowers the patch resonance slightly, so the patch size should be re-tuned in an EM solver with the final stack.

## 9. Thermal

In the worst case (CW, saturated, 45 °C coolant), each QPD1022 dissipates 4.5 W and its channel reaches 100 °C. That is far inside the datasheet's rating point (160 °C at 85 °C backside), mainly because the QFN's θJC is 6.2 °C/W. The QPD1022 paddle is soldered to an embedded copper **bridge coin** in the L5–L8 build-up; heat runs 3.2 mm sideways in the coin to a 2.0 × 3.5 mm copper boss exposed on L8 beside the package, which presses on a cold-plate pedestal through PTM7950. The GaAs dies sit on their own 1 mm coins the same way. The stack is 7.93 mm thick: 4.44 mm PCB + 0.04 mm PTM7950 + 3.45 mm aluminium cold plate with 1.5 mm liquid channels and milled pockets for the parts on L8.

| Path, per QPD1022 | R\_th (°C/W) | Basis |
| --- | --- | --- |
| Channel → package paddle | 6.2 | Qorvo datasheet θJC, CW, 7.6 W, 85 °C backside |
| Paddle → bridge coin (SAC305 reflow, 25 % voids allowed) | 0.6 | 1.7 × 1.7 mm paddle |
| Bridge coin, lateral 3.2 mm | 2.9 | C1100, 3.5 mm wide × 0.80 mm thick, k = 390 W/m·K |
| Boss → cold-plate pedestal | 0.7 | PTM7950, 0.04 mm bond line, 8.5 W/m·K, 7 mm² |
| Pedestal spreading | 0.4 | Al 6063 pedestal into the channel wall |
| **Total** | **10.8** | Tch = 45 + 6 + 4.52 × 10.8 = 100 °C |

The bridge coin costs about 7 °C against a coin directly under the paddle, but it keeps L1–L4 (antenna and stripline feed) unbroken above the PA. The panel heat load is 1.62 kW CW. Water–glycol at 3.5 L/min with a 5 K rise removes the TDD-averaged load.

## 10. Cost and size

At DigiKey's 100-piece prices the main panel items cost $22,599. This now includes the 8-layer sequential-lamination board with embedded resistors and the 256 TRX input connectors ($2,048), which the first estimate left out. With the bias electronics, assembly consumables and thermal parts of Section 13 (≈ $4.6 k, estimate) the panel is ≈ $27,199, down from ≈ $30 k for the TGF2933 design (−9 %). The panel is 581.2 × 581.2 mm (0.338 m²), the minimum allowed by λ/2 pitch at 8.4 GHz plus a 5 mm edge.

| Item | Basis | Cost (USD) |
| --- | --- | --- |
| QPD1022SR GaN 3x3 QFN x256 | $29.375 (DigiKey 2312-QPD1022SRCT-ND, 100 pc) | 7,520 |
| QPD2060D GaAs die x256 | $11.21 (DigiKey 2312-QPD2060D-ND, 100 pc) | 2,870 |
| QPD2018D GaAs die x512 | $9.19 (DigiKey 2312-QPD2018D-ND / RFMW, 100 pc) | 4,705 |
| Hybrid 8-layer PCB 0.338 m² incl. 768 die cavities + 256 embedded bridge coins | $2,800/m² | 946 |
| Sequential-lamination adder (buried L2–L4 / L3–L4, blind L8–L4 / L6 / L7), estimate |  | 250 |
| Ohmega-Ply embedded resistor layer on L4 (1,792 resistors), estimate |  | 250 |
| Rosenberger 18S101-40ML5 Mini-SMP (SMPM) SMD jack ×256 | $8.00 (DigiKey 1868-1077-ND) | 2,048 |
| Chip caps, resistors, decoupling (\~40 parts/path; Wilkinson and hybrid resistors now embedded) |  | 1,203 |
| PTM7950 TIM + Würth REDCUBE SMT power terminals (128) |  | 322 |
| Chip-and-wire assembly (768 GaAs dies, \~3,800 bonds) + reflow SMT incl. 256 QFN + RF test |  | 1,822 |
| Bias/sequencing (−5 V CP, 20→8 V buck, drain switch, DAC) ×16 tiles |  | 224 |
| Al cold plate with brazed channels |  | 380 |
| Cu bus bars, PSU interface |  | 60 |
| **Total (main items)** |  | **22,599** |

**Alternatives that were priced and rejected** (DigiKey, 100 pcs unless noted):

| Option | Per path | Why rejected |
| --- | --- | --- |
| TGF2933 die (previous final) | $50.18 | +$20.80 per path, needs AuSn + bond wires; θJC 16.7 °C/W |
| MACOM CGHV1F006S, 8 W DFN | ≈ €57 | Dearer than the QPD1022 |
| Qorvo CMD170P4 driver MMIC (30 dB, P1dB 28.3 dBm) instead of 3 GaAs dies | $53.41 | +$23.82 per path vs. the dies ($29.59) |
| Qorvo QPA2598 2.5 W GaN driver | $51.32 | Dearer than the dies |
| Qorvo CMD315C4 / CMD271P3 gain blocks | $33–74 | Too little power (P1dB 16.5–21 dBm) and still dearer |
| Qorvo TGA2627-SM | — | Discontinued |
| Amphenol SMP-MSLD-PCS18T SMP jack instead of SMPM | $5.22 | Cheaper by $2.78 per path, but the larger SMP footprint does not fit the column corner |

The driver dies stay because no packaged X-band driver on DigiKey is cheaper per path. Volume pricing for 1,000+ panels would be far below the 100-piece prices; RFMW already lists the QPD1022 at $24.89 for 250 pcs.

## 11. Antenna element (FDTD-designed, circularly polarised)

Each of the 1024 radiators is a dual-probe-fed stacked square patch, fed by a branch-line 90° hybrid for right-hand circular polarisation (RHCP). Over 7.125–8.4 GHz the element has input S11 < −15 dB, boresight axial ratio ≤ 1.43 dB and LHCP cross-polarisation ≤ −18.4 dBic with the stripline feed of the final board. These results come from a 3-D FDTD solver written for this project.

**Geometry.** The driven patch is 9.0 × 9.0 mm on L2, over 1.524 mm RO4730G3. The parasitic patch is 9.0 × 9.0 mm on L1, over another 1.524 mm of RO4730G3. Two probes sit 3.6 mm from the centre, on the x and y axes. The first stack-up (0.76 + 0.51 mm) was simulated and rejected: it gave only ≈ 4 % bandwidth, and even with a matching network the worst in-band S11 was −5 dB. The parasitic size is critical: 9.6 mm collapses the band to a matched worst case of −1.7 dB.

&#91;image: Element layout\]

*Figure 11.1 — Element top view and the first (microstrip) CP feed, drawn to scale. The built board uses the same hybrid-plus-match circuit as stripline on L4 (Figure 8.3).*

**FDTD model.** Yee grid 0.4 × 0.4 × 0.254 mm, so patch size is resolved to ±0.2 mm. The ground plane is infinite (it represents the array panel), with graded absorbing walls. Ports are 50 Ω lumped coaxial probes, run for 10,000 time steps. S-parameters come from DFTs of port voltage and current. The boresight far field and patterns come from E and H on a plane above the antenna (equivalence principle).

| Quantity (7.125–8.4 GHz) | Result |
| --- | --- |
| Probe port impedance | 47–92 Ω + j32–84 Ω (probe inductance) |
| Probe port \|S11\| without matching | −4.4 to −10.6 dB |
| Isolation between the X and Y probes | −18.9 to −23.9 dB |
| Per-probe match (stripline on L4, εr 3.62, b = 0.526 mm) | 80 Ω line, 49.9° (0.107 × 2.816 mm) + 15 Ω open stub, 8.1° (1.505 × 0.458 mm) |
| Branch-line hybrid (stripline on L4) | 35.4 Ω arms 0.505 × 5.08 mm, 50 Ω arms 0.290 × 5.08 mm, rotated 45°; isolated port to an embedded 50 Ω resistor and a buried via to L3 |
| Hybrid balance | −3.20 to −3.61 dB per output, 89–91° |
| Element input S11 (hybrid + match) | ≤ −15.0 dB |
| Boresight axial ratio | ≤ 1.43 dB |
| LHCP (cross-pol) realized gain | ≤ −18.4 dBic |
| RHCP realized gain | 2.3–3.4 dBic (lower bound, see note) |
| Power lost in the hybrid's isolated load | ≤ 10.9 % |

&#91;image: Element performance\]

*Figure 11.2 — Probe-port S11 and isolation, element input S11, axial ratio and RHCP/LHCP gain; hybrid vs λ/4 delay line.*

&#91;image: Patterns\]

*Figure 11.3 — Normalised RHCP/LHCP patterns at 7.1, 7.75 and 8.4 GHz (φ = 0° and 90° cuts).*

The gain is a lower bound because the far field is integrated over a truncated aperture plane (26 × 26 mm), which also broadens the computed patterns. A stacked patch on a large ground typically reaches 6–7 dBic. Absolute gain should be cross-checked in openEMS or a commercial EM tool. The buried probe vias (L2–L4) are not EM-simulated.

**Stripline version of the feed.** In stripline a 100 Ω line would be only 0.056 mm wide, so the probe match was re-optimised with Z ≤ 80 Ω. The result keeps S11 ≤ −15 dB and AR ≤ 1.43 dB, but the isolated load now takes up to 10.9 % of the power (6.9 % with the microstrip match). **Thickness budget:** PCB 4.44 mm + 0.04 mm PTM7950 + 3.45 mm cold plate (1.5 mm channels) = 7.93 mm, still ≤ 8 mm.

&#91;image: Final stack-up\]

*Figure 11.4 — Final 8-layer stack-up with the 1.524 + 1.524 mm antenna cores, PTM7950 interface and 3.45 mm cold plate (same as Figure 8.2).*

## 12. Equal path delay and how the circular polarisation is made

All four antennas of a column see the same delay (52.673 mm of stripline from the PA via to every hybrid, 334 ps at εr = 3.62, 0 ps and 0° apart across the band), because every branch of the 1:4 Wilkinson is drawn to the same length. The 90° needed for circular polarisation is created inside each element by an identical branch-line hybrid, not by unequal feed lengths, so it does not upset that equality.

**Equal delay, step by step**

1. **Inside a column:** the 2-level Wilkinson has identical lengths on every branch (level 1: 25.876 mm, level 2: 24.576 mm, 52.673 mm to each element, measured on the drawn layout; stripline is TEM, so this delay does not disperse). Equal lengths give equal *time* delay, not just equal phase at one frequency, so the four elements stay co-phased over the whole 1.275 GHz band.
2. **Inside each element:** every element carries the same hybrid and the same match. Whatever delay they add is common to all 1024 elements.
3. **Between columns (256 TX paths):** all paths are the same design, with total group delay 1.23 ns that varies by 71 ps across the band (stage matching networks). The variation is identical in every path. Only manufacturing tolerance differs from path to path, and the TRX removes that with per-channel delay/phase calibration through a loop-back coupler.
4. **Beam steering:** the TRX steers digitally. Applied as a phase only, a 45° beam would squint to 50.4° at 7.125 GHz and 40.8° at 8.4 GHz. Applied as a true time delay (digital fractional-delay filters per column), it stays at 45° at every frequency. Within one 400 MHz carrier, even phase-only steering moves the beam by only about ±1.5°.

**Steering range of this architecture.** Each TRX drives one column of four elements with a fixed, equal feed, so the column is a sub-array. Across the 32 columns of the panel the TRX can steer about ±60° in azimuth; at 60° the delay between neighbouring columns is 17.85 mm × sin 60° / c = 51.5 ps (144° at 7.76 GHz), and 1.65 ns across the 571 mm aperture. In elevation the 8 sub-array rows are 71.4 mm (≈ 1.85 λ) apart, so steering is limited to about ±5–7° before grating lobes rise. This trade is common in base stations: users are spread mostly in azimuth, and 1024 antennas are driven by 256 TRX.

**Why a hybrid, not a λ/4 delay line**

| CP feed | X–Y phase across the band | Axial ratio with the real antenna | LHCP cross-pol | Where reflections go |
| --- | --- | --- | --- | --- |
| Branch-line hybrid (chosen) | 89.0–91.1° | ≤ 1.40 dB | ≤ −19.2 dBic | Equal reflections from the two probes cancel at the input and are absorbed in the 50 Ω isolated-port load, so the PA always sees a good match |
| Wilkinson + λ/4 extra line | 82.7–97.5° | ≤ 2.44 dB | ≤ −13.2 dBic | Partly back toward the PA |

A λ/4 line gives exactly 90° only at 7.76 GHz; it is a delay, so its phase scales with frequency (±7.5° at the band edges). The hybrid's 90° comes from coupling between its arms and stays within ±1.1°. Handedness is set by which output feeds which probe; swapping them gives LHCP with no other change.

&#91;image: Delay and CP\]

*Figure 12.1 — Group delay to the four antennas and of the whole TX path; X–Y phase and feed-limited axial ratio, hybrid vs λ/4 delay line.*

## 13. Bill of materials (real part numbers)

Every electrical part has a manufacturer part number. Custom mechanical parts (coins, cold plate, bus bars) are specified by material and size. Quantities are per panel.

| Function | Part | Qty / panel | Note |
| --- | --- | --- | --- |
| Final PA | Qorvo QPD1022SR, 3 × 3 mm QFN (DigiKey 2312-QPD1022SRCT-ND) | 256 | Section 2; reflow-soldered |
| Driver 3 | Qorvo QPD2060D (2312-QPD2060D-ND) | 256 |  |
| Drivers 1–2 | Qorvo QPD2018D (2312-QPD2018D-ND) | 512 |  |
| Antenna laminate | Rogers RO4730G3, 1.524 mm (0.060″), LoPro foil, Dk 3.0 | 2 cores | Stacked patch, L1–L2–L3 |
| RF laminates | Rogers RO4350B, 0.254 mm (10 mil) and 0.168 mm | 3 cores | L3–L4 and L4–L5 stripline, L7–L8 microstrip |
| Bonding | Rogers RO4450F bondply, 0.102 mm, Dk 3.52 | 3 plies | Sequential lamination: L2–L4 sub-stack first (buried probe vias), then L1 and L5–L8 |
| DC / bias layers | High-Tg FR4 (Tg ≥ 170 °C), 0.10 mm | 2 cores | L5–L6–L7 |
| Embedded resistors | Ohmega-Ply 25 µm NiP, 50 Ω/sq, on the L4 copper | 1,792 | 768 Wilkinson 100 Ω (3 per column) + 1,024 hybrid isolated-port 50 Ω |
| TRX input connector | Rosenberger 18S101-40ML5 Mini-SMP (SMPM) SMD jack (DigiKey 1868-1077-ND) | 256 | One per TX path on L8, blind-mate to the TRX board through holes in the cold plate |
| Power terminals | Würth REDCUBE SMT terminals, +20 V / GND | 128 | 8 per tile (4 × +20 V, 4 × GND), 16 blind vias each to L6 / L7 |
| DC blocks, RF bypass | Murata GJM1555C1H100GB01D 10 pF C0G 0402 (DigiKey 490-8077-1-ND); GJM1555C1H200GB01D 20 pF | 2,048 + 1,024 | High-Q GJM series |
| Stabiliser capacitors | Murata GJM1555C1H1R0BB01D, 2R2, 1R5 (1.0 / 2.2 / 1.5 pF) | 1,024 | 1.0 pF for the QPD1022 stage (0.96 pF optimum) |
| Thin-film RF resistors | Vishay FC0402E series: 50R0 (gate-bias line), 1001 (1 kΩ QPD2060D gate feed), 3000 (300 Ω stabiliser), 14R7, 10R0, 17R4 / 294R (3 dB input pad) | ≈ 3,600 | Rated to 40 GHz; the QPD1022 stage needs no series R (R0 = 0.1 Ω) |
| Drain decoupling | Murata GRM155R71H104KE14D 100 nF, GRM21BR61E106KA73L 10 µF | 1,024 each |  |
| Tile bulk capacitance | Panasonic 25SVPF180M 180 µF 25 V OS-CON | 64 | 4 per tile |
| Gate bias DACs | TI AFE20408 (8 DACs, negative range, fast TDD gate switches), VQFN-32 5 × 5 mm | 128 | 8 per tile: 64 gate lines (D1, D2, D3, PA per column), PA in closed-loop IDQ 50 mA |
| −5 V rail | ADI ADP5600 (inverter + LDO) | 16 |  |
| 8 V rail for GaAs | TI LMR33640 (36 V in, 4 A) | 32 | 2 per tile: one per tile row, feeds that row's +8 V bus on L6 |
| Drain TDD switch | Vishay SiSS27DN P-MOSFET (−30 V, 5.6 mΩ) | 32 | 2 per tile |
| GaAs die attach | Indium Corp. AuLTRA ThInFORMS 80Au20Sn preform, 8.9 µm | 768 | GaAs dies only |
| QFN attach | SAC305 Type 4 no-clean solder paste (e.g. Indium 8.9HF), stencil 0.1 mm with windowed paddle | ≈ 30 g | 256 QPD1022 |
| Bond wire | 0.7 mil (18 µm) Au wire | ≈ 3,800 bonds | GaAs dies only |
| Heat spreaders | Cu C1100 embedded coins: 256 bridge coins 7.5 × 3.5 × 0.8 mm with an exposed boss (QPD1022), 768 die coins 1 × 1 mm | 1,024 | Made by the PCB fabricator |
| Thermal interface | Honeywell PTM7950 phase-change pad, 0.25 mm (≈ 0.04 mm bond line), 8.5 W/m·K | ≈ 0.34 m² |  |
| Cold plate | Al 6063, vacuum-brazed, 3.45 mm, 1.5 mm channels, milled pockets, boss pedestals and 256 connector holes | 1 | Custom |
| Bus bars | Cu C110, tin-plated, 4 × 10 mm | 5 | Custom |
| Coolant | 50 / 50 water–propylene glycol, 3.5 L/min | — |  |

The added passives, bias, assembly and thermal parts cost roughly $4.6 k per panel (estimate), which brings the panel total to about $27,199. Two values were rounded to the nearest available part: the QPD2060D stabiliser (9.3 → 10 Ω) and the QPD1022 stabiliser capacitor (0.96 → 1.0 pF). Stability should be re-checked once the vendor S-parameters of these exact parts are imported.

## 14. Tools, limitations, sources

Simulation and layout used open-source tools: Python 3 (NumPy, SciPy, Matplotlib) with simulator code written for this project, and KiCad 10 for the PCB (DRC, Gerber/drill, 3D views). The free LTspice 26 (Analog Devices) was used as an independent circuit check. No commercial EDA tool was used.

| Script | What it does |
| --- | --- |
| gan\_hb.py | Angelov large-signal model and 7-harmonic harmonic-balance solver |
| calib\_qpd1022.py, calib\_qpd2018d.py (calib\_tgf2933.py kept for the previous revision) | Fit the models to the Qorvo datasheet load-pull / typical data |
| pcb\_stage.py, run\_pa\_q.py, run\_d3.py, run\_driver.py, vd\_sweep.py | Load-pull maps, RO4350B microstrip matching synthesis, stability (μ, 0.05–40 GHz), HB with real networks |
| networks.py, wilkinson.py | Microstrip models (Hammerstad–Jensen, Kirschning–Jansen, conductor/dielectric/roughness loss), 1:4 Wilkinson |
| chain4.py | 4-stage cascade, pad choice, lineup |
| lin4.py, ofdm\_lin.py | 400 MHz OFDM, CFR, DPD, ACLR, EVM, IMD3 |
| system4.py | Thermal, supply drop, cost |
| layout\_hybrid.py, layout\_pcb3.py, fig\_calib\_q.py | To-scale microstrip layout, tile/panel/stack-up/power drawings, calibration plot |

Antenna and CP scripts: **fdtd.py** (3-D Yee FDTD: lumped coaxial ports, graded absorbing walls, run-time DFT, equivalence-principle far field), **ant\_opt.py / ant\_eval1.py / ant\_final.py** (geometry search and final runs), **cp\_feed.py** (branch-line hybrid, Wilkinson + λ/4 alternative, per-probe matching, combination with the FDTD 2-port data), **ant\_post.py** (axial ratio, RHCP/LHCP gain, patterns) and **delay\_cp.py** (group delay to each antenna and of the whole path, beam squint).

Layout and cross-check scripts of this revision: **stripline.py** (stripline impedance, length and loss), **cp\_feed\_sl.py** (stripline probe match and hybrid), **layout\_l4.py** (L4 feed geometry, equal-length check), **layout\_l8.py** + **show10.py** (L8 line-up geometry and placement search), **geom.py** (clearance checker), **kicad\_gen.py** (tile assembly, A\* bias router on L6, stitching, KiCad writer), **refit\_omn\_geo.py** (OMN refit with the layout constraint), **fig\_layout8.py** (layout figures) and **gen\_ltspice.py** (LTspice netlists). LTspice was run as the circuit cross-check (Section 15). Still recommended: openEMS for 3-D EM of the patch in the final stack, the buried probe vias, the L8→L4 blind via and the stripline hybrid.

**Limitations**

- The models are fitted to datasheet data, not taken from Qorvo's encrypted Modelithics libraries. For the GaAs dies only headline numbers were available.
- GaAs bond wires are modelled as fixed 0.30 nH; real length and loop height must be held during assembly. The QPD1022 lead-to-pad step is modelled as 0.05 nH.
- Microstrip discontinuities (T-junctions, steps, stub ends) are not EM-simulated.
- The PA model is quasi-static and memoryless: no trapping, self-heating or memory effects.
- Costs use distributor 100-piece prices.

* The QPD1022 datasheet gives load-pull only at 32 V. The 20 V operating point relies on the Angelov model's voltage scaling; a 20 V load-pull measurement (or the Modelithics model) should confirm Psat and PAE before layout freeze.
* The QPD1022 model has no DC data, so its pinch-off voltage is not physical (Section 3); only the bias current is used.

- The tile file stops at the bias interface pads: the tile controller (AFE20408 DACs, bucks, drain switches) is specified but not yet placed and routed.
- The antenna cores are 1.626 mm with bondply, not the 1.524 mm of the FDTD model; the patch size must be re-tuned in an EM solver before fabrication.
- The 1 kΩ gate feed of the QPD2060D and the stripline discontinuities (T-junctions, bends, via transitions) are not re-simulated.

**Sources**

- [Qorvo QPD1022 datasheet Rev. H (Dec 2025)](https://www.mouser.lt/datasheet/3/1081/1/QPD1022_Data_Sheet.pdf): load-pull tables 2–10 GHz, θJC, ratings
- [Qorvo QPD1022 product page](https://www.qorvo.com/products/p/QPD1022)
- [DigiKey QPD1022SR listing](https://www.digikey.com.br/en/products/detail/qorvo/QPD1022SR/24611232) and [RFMW QPD1022 pricing](https://store.qorvo.com/ProductDetail/QPD1022-Qorvo/608351/)
- Rejected alternatives: [DigiKey CGHV1F006S](https://www.digikey.fr/en/products/detail/macom-technology-solutions/CGHV1F006S/5280225), [DigiKey CMD170P4](https://www.digikey.com/en/products/detail/qorvo/CMD170P4/24611162), [DigiKey QPA2598](https://azcus.digikey.com/en/products/detail/qorvo/QPA2598TR7/25855537), [Qorvo TGA2627-SM (discontinued)](https://www.qorvo.com/products/d/da004306)
- Previous revision (TGF2933):

* Qorvo, [TGF2933 datasheet Rev. A](https://static.chipdip.ru/lib/038/DOC028038169.pdf): load-pull tables, θJC, ratings
* [Qorvo TGF2933 product page](https://www.qorvo.com/products/p/TGF2933)
* [Qorvo QPD2018D product page](https://www.qorvo.com/products/p/QPD2018D)
* [DigiKey QPD2018D listing](https://www.digikey.com/en/products/detail/qorvo/QPD2018D/24611245)
* [Qorvo QPD2060D product page](https://www.qorvo.com/products/p/QPD2060D)
* [DigiKey QPD2060D listing](https://www.digikey.in/en/products/detail/qorvo/QPD2060D/24718260)
* [Findchips stock and price for TGF29xx at DigiKey](https://www.findchips.com/search/TGF29)
* [Qorvo TGF2942 page (discontinued)](https://qorvo.com/products/p/TGF2942)
* I. Angelov et al., IEEE Trans. MTT, 1992 (model); E. Hammerstad & Ø. Jensen, IMS 1980 and M. Kirschning & R. Jansen, Electron. Lett. 1982 (microstrip); M. Edwards & J. Sinsky, IEEE Trans. MTT, 1992 (μ); 3GPP TS 38.104 (ACLR, EVM). These journal references are cited from memory.

Layout revision:

- [TI AFE20408 product page and datasheet](https://ti.com/product/AFE20408) (8-channel PA bias controller, VQFN-32 5 × 5 mm)
- [DigiKey Rosenberger 18S101-40ML5 Mini-SMP PCB connector](https://www.digikey.com/en/products/detail/rosenberger/18S101-40ML5/13881227)
- [DigiKey Amphenol SMP-MSLD-PCS18T SMP jack (rejected alternative)](https://azcus.digikey.com/en/products/detail/amphenol-rf/SMP-MSLD-PCS18T/10413707)

## 15. LTspice cross-check

LTspice reproduces the Python results within 0.5 dB of output power and 0.4 dB of small-signal gain. The netlists are written by gen\_ltspice.py from the same design files, with ideal (lossless, non-dispersive) T-lines at the Python electrical lengths and the same Angelov QPD1022 model as a behavioural source. They were run on LTspice 26.0.1 on the student's PC.

| Check | LTspice | Python | Agreement |
| --- | --- | --- | --- |
| QPD1022 stage S21 at 7.125 / 7.76 / 8.4 GHz | 10.0 / 10.1 / 10.5 dB | 9.7–10.1 dB | within 0.4 dB (lossless lines) |
| QPD1022 stage S11 at 7.125 / 7.76 / 8.4 GHz | −10.6 / −9.6 / −15.8 dB | −10.1 to −17.7 dB | same shape |
| Large signal, 7.76 GHz, 27.6 dBm in | 37.3 dBm, 9.7 dB, PAE 50.3 %, Vds peak 37.4 V | 37.8 dBm, PAE 56.1 % | −0.5 dB, −6 points |
| Gain expansion before compression | +2.3 dB | up to +1.5 dB | same trend |
| 1:4 Wilkinson | −6.02 dB, S11 < −22 dB, out4/out1 = 0 dB, 0° | −6.81 to −6.93 dB with stripline loss | difference = line loss |
| Branch-line hybrid | 0 to −0.4 dB, 89–91°, −16 dB at band edges | −0.02 to −0.4 dB, 88.9–91.1° | identical |

| Pin (dBm) | 10 | 20 | 24 | 26 | 27 | 27.6 | 28 | 29 | 30 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Pout (dBm) | 19.2 | 31.1 | 35.6 | 36.8 | 37.1 | 37.3 | 37.4 | 37.6 | 37.8 |
| PAE (%) | 5.0 | 26.9 | 45.4 | 50.1 | 50.6 | 50.3 | 50.0 | 48.7 | 46.7 |

The transient result sits about 6 PAE points below the harmonic balance because it keeps every harmonic (HB keeps 7), its non-dispersive lines put the drain-bias line's 2f₀ short at a slightly different impedance, and the DC feeds are real chokes rather than ideal bias.

## 16. Compliance with the project criteria

| Criterion (weight) | Requirement | Result | Where |
| --- | --- | --- | --- |
| Band | 7.125–8.4 GHz | One fixed design over the whole band | 4–6 |
| Inputs / antennas | 256 TDD TRX at 0 dBm, 1024 antennas | 256 paths, each 1:4 to stacked RHCP patches | 2, 11 |
| Output power | ≥ 33 dBm per path, ≥ 27 dBm per antenna | 36.5–37.1 / 30.4–31.1 dBm | 5 |
| Transistor-level design, real parts | DigiKey parts, real models | QPD1022, QPD2060D, QPD2018D; datasheet-calibrated Angelov models; HB and LTspice | 3, 4, 15 |
| Power efficiency (30 %) | maximise | Path PAE 40.6 % (CW, incl. buck); PA stage 54.5–56.0 %; 19.8–20.1 % with 8 dB-PAPR OFDM | 7 |
| Linearity at full power (15 %) | report | ACLR −53.6 to −51.8 dBc, EVM 1.6 % with CFR + DPD | 6 |
| Cost (15 %) | minimise | ≈ $27.2 k per panel at 100-piece prices, every part priced | 10, 13 |
| Panel size (5 %) | minimise | 581 × 581 mm, λ/2 pitch at 8.4 GHz + 5 mm edge | 10 |
| Single supply, GND/supply distribution | careful | 20 V only; L6 plane, row +8 V buses, 3 GND planes, 1,176 stitching vias per tile, 19 mV drop | 8 |
| Mixed PCB materials, thickness incl. cooling | ≤ 8 mm | RO4730G3 + RO4350B + RO4450F + FR-4; 7.93 mm | 8, 9 |
| Circuit design (10 %) | — | Load-pull, matching, stability μ > 1 to 40 GHz, bias sequencing | 4 |
| Report (10 %) with layout to the final PCB | — | KiCad tile: DRC 0 / 0, Gerber + drill, 3D views | 8 |
| Antenna: equal delay and CP | teacher will ask | 52.673 mm per branch, hybrid 90° ± 1°, AR ≤ 1.43 dB | 11, 12 |

Delivered files (student's PC, folder "Claude Ee 433"): kicad/ee433\_tile.kicad\_pro and .kicad\_pcb, kicad/gerber (Gerber X2, drill, drill maps, job file) and ee433\_tile\_gerber\_drill.zip, kicad/DRC\_final.rpt, the two 3D renders, ltspice/ netlists and results, and simulation/ with every script.
