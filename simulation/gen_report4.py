"""Build the v4 (QPD1022) report sections as markdown from the simulation JSON files."""
import json, numpy as np, pickle
import calib_qpd1022 as C

ch = json.load(open('chain4.json')); sy = json.load(open('system4.json')); ln = json.load(open('lin4_results.json'))
pa = json.load(open('pcb_pa_q.json')); fit = json.load(open('qpd1022_fit.json'))
cal = json.load(open('calib_table_q.json')); dq = json.load(open('pcb_driver.json')); d3 = json.load(open('pcb_d3.json'))
dims = {r[1]: r for r in json.load(open('layout_dims.json')) if r[0].startswith('QPD1022')}
VD = json.load(open('vd_sweep.json'))
rows = ch['rows']; P = ch['pa']; F = ln['full']
R = pickle.load(open('hb_cache4.pkl', 'rb'))
vdmax = max(max(q['vdmax'] for q in R[f][1]) for f in R)
rng = lambda k, fmt='%.1f', rs=rows: (fmt + '–' + fmt) % (min(r[k] for r in rs), max(r[k] for r in rs))
pant = rng('P_ant'); ppath = rng('P_path'); paepa = rng('PAE_pa'); paepath = rng('PAE_path')
eff = sy['eff_band']; Tj = sy['Tj']; diss = sy['diss_pa']
fx = dict(zip(fit['names'], fit['x']))
cost = sy['cost']; core = sy['cost_total']; extra = 4600.0; total = core + extra
old_total = 30000.0
mu = ch['mu']
dpdc = [F[k]['dpdcal'] for k in ('7.125', '7.635', '8.400')]
aclr = '−%.1f to −%.1f' % (-min(d['ACLR'] for d in dpdc), -max(d['ACLR'] for d in dpdc))
pae_ofdm = '%.1f–%.1f' % (min(d['PAE'] for d in dpdc), max(d['PAE'] for d in dpdc))
raw = [F[k]['raw'] for k in ('7.125', '7.635', '8.400')]
S = {}

S[0] = f"""## 1. Executive summary

Every TX path uses only transistors sold by DigiKey: Qorvo QPD2018D ×2 → QPD2060D → **QPD1022** (packaged GaN, 3 × 3 mm QFN). Each path delivers {ppath} dBm, which is {pant} dBm per antenna (spec: 33 / 27 dBm), across 7.125–8.4 GHz from the 0 dBm transceiver input. Replacing the bare-die TGF2933 with the QPD1022 cuts the panel cost from ≈ $30 k to ≈ ${total/1000:.1f} k, raises path efficiency and lowers the junction temperature from 176 °C to {Tj:.0f} °C.

| Item | Specification | This design (simulated with datasheet-calibrated models) |
| --- | --- | --- |
| Band | 7.125–8.4 GHz | 7.125–8.4 GHz, one fixed design |
| Psat per path / per antenna | ≥ 33 / ≥ 27 dBm | {ppath} / {pant} dBm |
| Transistors (all DigiKey) | any technology | QPD1022 GaN-on-SiC 0.25 µm in 3 × 3 mm QFN (final); QPD2060D + 2 × QPD2018D GaAs pHEMT 0.25 µm dies (drivers) |
| PA stage PAE (QPD1022) at operating point | — | {paepa} % |
| Whole-path PAE incl. drivers, divider, via, 8 V buck | — | {eff:.1f} % band average ({paepath} % without the buck loss) |
| Linearity, 400 MHz OFDM 256-QAM, full power | — | CFR + calibrated DPD: ACLR {aclr} dBc, EVM 1.6 % |
| Stability | unconditional | μ > 1.005 from 0.1 to 40 GHz for every stage (PA stage {mu['pa']:.3f}) |
| Peak drain voltage | no breakdown | {vdmax:.1f} V vs. 100 V BV_DG (QPD1022) |
| Supply | single rail | 20 V bus; local 8 V buck and −5 V charge pump per tile |
| Thickness incl. cooling | ≤ 8 mm | 7.93 mm (8-layer PCB 4.44 + TIM 0.04 + cold plate 3.45) |
| Panel size | minimise | 581 × 581 mm |
| Worst-case junction temperature | — | {Tj:.0f} °C (CW, 45 °C coolant; the datasheet ratings are given at 160 °C channel) |
| Parts cost | minimise | ≈ ${total:,.0f} per panel, down from ≈ $30,000 (DigiKey 100-piece prices; Sections 10 and 13) |

**Antenna.** Each element is an FDTD-designed dual-probe stacked patch with a branch-line hybrid for RHCP. Over the band it gives input S11 < −15 dB, axial ratio ≤ 1.4 dB and cross-pol ≤ −19 dBic (Section 11). Equal path delay and the 90° feed are explained in Section 12.

**Layout (this revision).** The board is now drawn to the final PCB in KiCad 10: an 8-layer, sequentially laminated stack with the CP feed as stripline on L4 and the PA line-up as microstrip on L8 (Section 8). One 142.8 mm tile (64 elements, 16 TX paths) passes KiCad DRC with 0 violations and 0 unconnected items, and Gerber/drill files are exported. The four feed paths of every column are 52.673 mm each.

**What changed in this revision (cost reduction).** The final transistor was the TGF2933 bare die ($50.18). It is now the Qorvo QPD1022 in a plastic 3 × 3 mm QFN ($29.38 at 100 pcs). The QFN is reflow-soldered like any SMT part, so 256 AuSn die attaches and their wire bonds disappear. Packaged driver MMICs were also priced; every one cost more per path than the two QPD2018D + QPD2060D dies ($29.59), so the drivers stay (Section 10)."""

S[1] = f"""The TX path uses one packaged GaN transistor and three bare-die GaAs transistors, all from Qorvo and listed by DigiKey. The GaAs dies are mounted chip-and-wire on copper coins; the QPD1022 QFN is soldered with its paddle on a coin. All matching is microstrip on the RO4350B layer.

| Role | Part (DigiKey no.) | Technology | Key datasheet values | Price, 100 pc |
| --- | --- | --- | --- | --- |
| Final PA (1 per path) | [QPD1022SR](https://www.qorvo.com/products/p/QPD1022) (2312-QPD1022SRCT-ND) | GaN-on-SiC 0.25 µm, DC–12 GHz, 16-pin 3 × 3 × 0.85 mm QFN | 10 W P3dB; 40.0 dBm, 45 % PAE, 12.2 dB linear gain at 9 GHz, 32 V, 50 mA; VD 12–40 V; BV_DG 100 V; θJC 6.2 °C/W | $29.38 |
| Driver 3 | QPD2060D (2312-QPD2060D-ND) | GaAs pHEMT 0.25 µm, 600 µm | P1dB 28 dBm, 12 dB, 55 % PAE at 12 GHz; 8 V, 97 mA | $11.21 |
| Drivers 1 and 2 | QPD2018D (2312-QPD2018D-ND) | GaAs pHEMT 0.25 µm, 180 µm | P1dB 22 dBm, 14 dB, 55 % PAE at 12 GHz; 8 V, 29 mA | $9.19 |

**Signal path per TRX input:** 3 dB pad → QPD2018D → QPD2018D → QPD2060D → QPD1022 (20 V, IDQ 50 mA) → 2-level 1:4 Wilkinson on RO4350B → 4 stacked patches (one vertical column).

**Why the QPD1022.** It is the cheapest GaN transistor on DigiKey rated to 12 GHz with enough power for one path. The alternatives priced were the MACOM CGHV1F006S (8 W DFN, ≈ €57 at 100 pcs) and the TGF2933 die ($50.18). Its QFN removes the eutectic die attach, the CuMo carrier and the gate/drain bond wires of the final stage.

**Why one PA per path, not per antenna.** Each antenna needs only ≈ 0.5 W, and no GaN transistor that small is in production for X-band. One 10 W QPD1022 per path, backed to 20 V so it saturates near 38 dBm, is cheaper and more efficient than four larger parts. The divider loss after it is 6.7 dB (0.7 dB above ideal).

**Why 20 V.** The datasheet allows 12–40 V. Load-pull with the calibrated model at 7.76 GHz gave {VD['20'][0]:.1f} % PAE at 36.5 dBm output for 20 V, against {VD['24'][0]:.1f} % (24 V), {VD['28'][0]:.1f} % (28 V) and {VD['32'][0]:.1f} % (32 V). At 20 V the device saturates just above the needed power instead of running 4 dB backed off. It also keeps the 20 V bus of the earlier design unchanged."""

calrows = '\n'.join(f"| {f} GHz, {'power' if t == 'P' else 'eff.'}-tuned | {P3:.1f} / {p3:.1f} | {E3:.1f} / {e3:.1f} | {G3:.1f} / {g3:.1f} |"
                    for (f, V, t, P3, p3, E3, e3, G3, g3) in cal)
dP = [r[4] - r[3] for r in cal]; dE = [r[6] - r[5] for r in cal]; dG = [r[8] - r[7] for r in cal]
S[2] = f"""## 3. Transistor models calibrated to the Qorvo datasheets

The QPD1022 model reproduces Qorvo's measured load-pull P3dB within {min(dP):+.1f} to {max(dP):+.1f} dB, PAE within {min(dE):+.1f} to {max(dE):+.1f} points and gain at P3dB within {min(dG):+.1f} to {max(dG):+.1f} dB at all 8 published points from 4 to 10 GHz.

**What "real model" means here.** Qorvo's official nonlinear models are Modelithics libraries (HMT-QOR-QPD1022-001). They are encrypted and run only in licensed ADS, Microwave Office or Cadence, so no open-source simulator can load them. The open-source flow therefore fits an Angelov large-signal model to the manufacturer's own published measurements and simulates under the same conditions the datasheet used.

**QPD1022 fit procedure.** The datasheet ([Rev. H, Dec 2025](https://www.mouser.lt/datasheet/3/1081/1/QPD1022_Data_Sheet.pdf)) gives pulsed load-pull at 32 V, IDQ = 50 mA, referenced to the package leads, with 3 dB compression counted from peak gain. Harmonic balance is run with exactly those conditions and the tabulated Zs(f₀) and ZL at 4, 6, 9 and 10 GHz, power- and efficiency-tuned. The fit targets are P3dB, PAE3dB and G3dB (24 numbers).

- **The package is part of the model.** Internal wires and lead frame are Lg, Ld (series) and Cpg, Cpd (shunt at the leads); common source Rs + jωLs couples the gate and drain loops.
- **Starting point from the impedances.** Before any harmonic balance, Cds, Ld, Cpd and Rd were fitted so that all eight datasheet ZL values transform to a real load at the current source (≈ 34 Ω power-tuned, ≈ 58 Ω efficiency-tuned). The same was done on the input with Zs. This explains why ZL turns capacitive above 8 GHz: Ld resonates with the output capacitance.
- **Refinement.** 20 parameters are then refined by Nelder–Mead and coordinate search.

| Point (32 V, 50 mA) | P3dB datasheet / model (dBm) | PAE datasheet / model (%) | G3dB datasheet / model (dB) |
| --- | --- | --- | --- |
{calrows}

![QPD1022 calibration](blob/f42cb35a-9fe9)

*Figure 3.1 — QPD1022: Qorvo datasheet load-pull measurements vs. calibrated model, simulated at the same source/load impedances (package leads).*

**Fitted QPD1022 parameters.** Effective periphery {fx['W']:.2f} mm, Ipk {fx['Ipk']:.2f} A/mm, P1 {fx['P1']:.2f} V⁻¹, α {fx['alpha']:.2f} V⁻¹, Cgs {fx['Cgs_min']*1e12:.2f}–{fx['Cgs_max']*1e12:.2f} pF/mm, Cds {fx['Cds']*1e12:.2f} pF/mm, Rg {fx['Rg']:.2f} Ω. Package: Lg {fx['Lg']*1e12:.0f} pH, Ld {fx['Ld']*1e12:.0f} pH, Ls {fx['Ls']*1e12:.0f} pH, Cpd {fx['Cpd']*1e12:.2f} pF. The model's pinch-off is a fitting variable, so its gate voltage at 50 mA ({pa['Vq']:.2f} V) differs from the datasheet's −2.8 V typical. In hardware the gate DAC sets IDQ = 50 mA in closed loop, so only the current matters.

**Solver fix found during this revision.** The harmonic-balance solver had treated Rs + jωLs separately in the gate and drain loops, without the shared-current coupling. For the earlier dies (Ls ≈ 6–8 pH) this changed nothing: the TGF2933 calibration cost is identical. For the packaged QPD1022 it made HB gain 1.5 dB higher than the S-parameter gain, so the coupling was added and the QPD1022 was recalibrated with it. HB and S-parameter gain now agree within 0.1 dB.

**QPD2018D and QPD2060D.** Qorvo publishes only headline values for these dies. A 0.25 µm GaAs pHEMT Angelov model with 5 free parameters was fitted to the QPD2018D values (12 GHz, 8 V, 29 mA). The model gives P1dB 22.3 dBm (datasheet 22), gain 14.3 dB (14) and PAE 50 % (55). The QPD2060D is the same process at 600 µm, so the same per-mm model is scaled by 600/180. The scaled model gives P1dB 27.8 dBm (28), gain 12.8 dB (12) and PAE 47.6 % (55), at 97 mA.

With a university ADS licence, the Modelithics models (HMT-QOR-QPD1022-001, HMT-QOR-QPD2018D-001, HMT-QOR-QPD2060D-001) can cross-check these results."""

y = pa['y']; x = pa['x']; Zo = pa['Zopt']
gss = [p['Gss'] for p in P]
from pcb_stage import stage_S, FB
_dev = C.make(np.array(fit['x'])); _S = stage_S(_dev, pa['Vq'], pa['Vd'], pa['x'], pa['y'], np.linspace(FB[0], FB[-1], 7))
_g = 20 * np.log10(abs(_S[:, 1, 0])); GS21 = '%.1f–%.1f' % (_g.min(), _g.max())
S[3] = f"""## 4. Stage design on RO4350B

The QPD1022 stage gives {min(p['P1'] for p in P):.1f}–{max(p['P1'] for p in P):.1f} dBm P1dB and {min(p['P3'] for p in P):.1f}–{max(p['P3'] for p in P):.1f} dBm P3dB across the band. Its output network on RO4350B costs only 0.13–0.16 dB.

**Flow per stage.** Every stage goes through the same five steps:

1. Load-pull at 7.125, 7.76 and 8.4 GHz using the calibrated model. The source is conjugate-matched and 2f₀ is shorted, because the drain-bias line will provide that short.
2. Fit the microstrip output network to the best-PAE impedance that still meets the power target (P3dB ≥ 38 dBm for the QPD1022).
3. Optimise the input network and RC stabilisation for flat gain and S11 < −10 dB, with μ > 1.03 required from 0.05 to 40 GHz.
4. Run harmonic balance (7 harmonics) with every network's real impedance at every harmonic.
5. Include the parasitics throughout: GaAs bond wires (2 × 0.7 mil Au, ≈ 0.30 nH), the QFN lead-to-pad step (0.05 nH) and the chip-capacitor Q (120).

**Topology (all stages).**

- **Input side:** DC block → series line → open stub → series line → λ/4 gate-bias line (70 Ω, 50 Ω at the cold end) → series R0 + (Rp ‖ Cp) stabiliser → bond wire or QFN lead → transistor.
- **Output side:** transistor → bond wire or QFN lead → near-λ/4 drain-bias line (60 Ω) to 20 pF + via → series line → open stub → series line → DC block. The drain-bias line also short-circuits 2f₀ at the drain.

| Stage | Load-pull optimum at the leads (7.1 / 7.8 / 8.4 GHz) | OMN loss | Stage gain in band (S21) | μ min (0.1–40 GHz) |
| --- | --- | --- | --- | --- |
| QPD1022, 20 V, 50 mA | {Zo[0][0]:.1f}{Zo[0][1]:+.1f}j / {Zo[1][0]:.1f}{Zo[1][1]:+.1f}j / {Zo[2][0]:.1f}{Zo[2][1]:+.1f}j Ω | 0.13–0.16 dB | {GS21} dB | {mu['pa']:.3f} |
| QPD2060D, 8 V, 97 mA | 33+j18 Ω (all three) | 0.09–0.10 dB | 9.6–10.8 dB | {mu['d3']:.3f} |
| QPD2018D, 8 V, 29 mA | 110+j70 / 100+j70 / 100+j70 Ω | 0.19–0.22 dB | 10.3–12.2 dB | {mu['drv']:.3f} |

The QPD1022 optimum is only ≈ 6–7 Ω because the package capacitance and lead inductance sit between the 34 Ω intrinsic load and the board. The first output element is therefore a wide 10 Ω line (4.39 × 3.03 mm) at the drain lead. In layout, the first fit put a 4.4 mm-wide stub only 0.12 mm from the package, on top of the QFN's side pins. The output network was refitted with the rule that the stub must clear those pins: the 10 Ω line grows to 52° and the stub becomes a narrow 66.5 Ω, 50.5° line. The match, the 2f₀ short and the PAE stayed the same (54.5–56.0 % stage PAE at 27.6 dBm drive).

![Stability](blob/ac54dde2-3682)

*Figure 4.1 — μ of each stage with its real networks, 0.05–40 GHz.*

Below 0.1 GHz the DC-blocking capacitors isolate each stage (|S21| → 0), and μ approaches 1 from below (minimum {pa['mu_min']:.3f}). This is not a gain condition, so it carries no oscillation risk.

**QPD1022 HB results with the real networks**

| f (GHz) | Gss (dB) | P1dB (dBm) | P3dB (dBm) | PAE @ P3dB (%) | Peak PAE (%) |
| --- | --- | --- | --- | --- | --- |
""" + '\n'.join(f"| {p['f']:.3f} | {p['Gss']:.1f} | {p['P1']:.1f} | {p['P3']:.1f} | {p['PAE3']:.1f} | {p['PAEmax']:.1f} |" for p in P) + f"""

![QPD1022 stage HB](blob/7cf691db-c6e2)

*Figure 4.2 — QPD1022 stage: Pout and gain, PAE and AM-PM at six frequencies.*

The drain swing peaks at {vdmax:.1f} V, far inside the 100 V BV_DG. At the low 50 mA quiescent current the gain rises by up to 1.5 dB before compression (class-AB gain expansion); DPD removes this (Section 6).

**Physical layout of the QPD1022 networks (from the optimised values).**

| Element | Z (Ω) | Electrical length | Width × length (mm) |
| --- | --- | --- | --- |
""" + '\n'.join(f"| {lab} | {dims[lab][2]:.1f} | {dims[lab][3]:.0f}° | {dims[lab][4]:.2f} × {dims[lab][5]:.2f} |" for lab in
                ['IMN TL1', 'IMN open stub', 'IMN TL2', 'drain bias λ/4 (2f0 short)', 'OMN TL1', 'OMN open stub', 'OMN TL2']) + f"""
| Stabiliser | {y[7]:.0f} Ω ‖ {y[8]:.2f} pF (no series R) | — | 0402 thin-film R, C0G C |

![Line-up layout](blob/3deb518e-31ba)

*Figure 4.3 — The four stages drawn to scale on RO4350B from the optimised line widths and lengths (GaAs dies on Cu coins with bond wires; QPD1022 QFN on a Cu coin; λ/4 bias lines; stabilisers).*

The complete 4-stage line-up is ≈ 95 mm long when drawn straight. On the tile it is folded inside the 17.85 × 71.4 mm column footprint."""

tab5 = '\n'.join(f"| {r['f']:.3f} | {r['P_d1']:.2f} | {r['P_d3']:.2f} | {r['P_pa_in']:.2f} | {r['P_pa']:.2f} | {r['comp']:+.1f} | {r['wilk']:.2f} | {r['P_ant']:.2f} | {r['P_path']:.2f} | {r['PAE_pa']:.1f} | {r['PAE_path']:.1f} | {r['Pdc_drv']:.2f} / {r['Pdc_pa']:.2f} |" for r in rows)
S[4] = f"""## 5. Lineup and power budget (0 dBm TRX → antenna)

With a 3 dB input pad, the chain drives the QPD1022 into saturation and puts {pant} dBm on every antenna. That is {min(r['P_ant'] for r in rows) - 27:.1f}–{max(r['P_ant'] for r in rows) - 27:.1f} dB above the 27 dBm requirement. Every stage is a harmonic-balance result with its real networks; interstage mismatch comes from each stage's S11.

| f (GHz) | D1 out (dBm) | QPD2060D out (dBm) | QPD1022 in (dBm) | QPD1022 out (dBm) | Compression (dB, − = expansion) | Wilkinson (dB) | Per antenna (dBm) | Per path (dBm) | QPD1022 PAE (%) | Path PAE (%) | Driver / PA DC (W) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
{tab5}

![Path output and efficiency](blob/efc2ea53-9e55)

*Figure 5.1 — Output per antenna and per path at 0 dBm TRX input; QPD1022 and whole-path PAE.*

"Per antenna" subtracts the stripline Wilkinson-plus-feed loss (52.673 mm on L4, column "Wilkinson") and 0.16 dB for the PA-output and probe vias. "Path PAE" counts the radiated power of all four antennas against the driver and PA DC power. The QPD2060D delivers {min(r['P_d3'] for r in rows):.1f}–{max(r['P_d3'] for r in rows):.1f} dBm, enough to saturate the QPD1022 everywhere; the weakest point is the 8.4 GHz band edge, which still gives {min(r['P_ant'] for r in rows):.1f} dBm per antenna.

![Wilkinson](blob/7aa4ea71-5dd7)

*Figure 5.2 — Two-level 1:4 Wilkinson circuit (S-parameters of the ideal network: S11 < −22.7 dB, isolation > 27 dB). On the board it is stripline on L4 between the L3 and L5 grounds: 70.7 Ω λ/4 arms 0.144 × 5.08 mm, 50 Ω lines 0.290 mm, Ohmega-Ply 100 Ω resistors. Each branch is 52.673 mm, which costs 0.79–0.91 dB on top of the 6.02 dB split (0.15–0.17 dB/cm).*

**Choosing the pad.** The 3 dB pad of the previous design was kept: the driver chain is unchanged and the QPD1022 needs the same ≈ 28 dBm drive as the TGF2933. The surplus above 27 dBm per antenna is kept because backing off a class-AB stage costs more DC than it saves."""

lt = []
for k in ('7.125', '7.635', '8.400'):
    for m, name in (('raw', 'PA path only'), ('dpdcal', 'CFR + calibrated DPD'), ('dpd', 'CFR + off-frequency DPD')):
        d = F[k][m]; lt.append(f"| {k} | {name} | {d['Pavg']:.1f} | {d['ACLR']:.1f} | {d['EVM']:.2f} | {d['PAE']:.1f} |")
S[5] = f"""## 6. Linearity at full power

At full power (OFDM peaks at the path's P3dB, {min(F[k]['Pavg'] for k in F):.1f}–{max(F[k]['Pavg'] for k in F):.1f} dBm average at the QPD1022 output), CFR plus a calibrated DPD gives ACLR {aclr} dBc and EVM 1.6 % at all three test frequencies. Without DPD the path reaches only {min(d['ACLR'] for d in raw):.0f} to {max(d['ACLR'] for d in raw):.0f} dBc, mainly because of the QPD1022's class-AB gain expansion.

The test signal is a 400 MHz NR-like carrier: 120 kHz SCS, 3168 subcarriers, 256-QAM. CFR is iterative clip-and-filter, which brings PAPR from 10.4 to 8.2 dB at a cost of 1.55 % EVM. The model is the AM-AM/AM-PM of the whole 4-stage path from harmonic balance, so driver compression is included.

Two DPD cases are reported:

- **Calibrated DPD:** identified at the operating frequency, 64-entry LUT, with 0.03 dB / 0.3° measurement noise.
- **Off-frequency DPD:** a stress case, identified on the HB curve 255 MHz away, to show what in-channel frequency dependence would cost.

| f (GHz) | Case | Pavg out (dBm) | ACLR (dBc) | EVM (%) | PAE with OFDM (%) |
| --- | --- | --- | --- | --- | --- |
""" + '\n'.join(lt) + f"""

![Linearity](blob/87f35183-a406)

*Figure 6.1 — ACLR, EVM and PAE vs average output for the real-part path.*

![Spectrum](blob/4821ca53-1337)

*Figure 6.2 — Output spectrum at the full-power point, 7.635 GHz.*

With calibrated DPD the OFDM PAE of the PA path is {pae_ofdm} %, against 13–16 % with the TGF2933. The gain expansion makes the uncorrected path worse than before, so per-frequency DPD calibration is required, as in any commercial massive-MIMO radio."""

S[6] = f"""## 7. Power efficiency

The whole TX path averages {eff:.1f} % PAE across the band at full power, counting the 92 %-efficient 20→8 V buck that feeds the GaAs drivers (TGF2933 version: 34.9 %). The QPD1022 stage alone reaches {paepa} %. In the worst case the panel draws {sy['Pbus_panel']/1000:.2f} kW from the 20 V bus ({sy['I_panel']:.0f} A) and radiates {sy['Prf_panel']/1000:.2f} kW.

| Where the power goes | Effect | Note |
| --- | --- | --- |
| Divider after the PA | 0.79–0.91 dB above the ideal 6.02 dB (≈ 18 % of RF) | 52.7 mm of stripline per branch; the price of one PA per four 0.5 W antennas and of keeping L1–L4 free of parts |
| Driver chain (2 × QPD2018D + QPD2060D) | 1.6–1.9 W of ≈ 11–13 W per path (≈ 15 %) | QPD2060D runs near P1dB to saturate the QPD1022 |
| QPD1022 output network | 0.13–0.16 dB | Microstrip on RO4350B, Q ≈ 120 chip capacitors |
| Model accuracy, 4–10 GHz | PAE within {min(dE):+.1f} to {max(dE):+.1f} points of the datasheet | See Section 3 |

With 8 dB-PAPR OFDM the class-AB path averages {pae_ofdm} % PAE (Section 6). A Doherty pair (two QPD1022 per path, +$29) would be the next efficiency step.

In TDD receive slots, each tile's PA drain supply is switched off by a P-MOSFET in under 1 µs."""

rth = sy['Rth']
S[8] = f"""## 9. Thermal

In the worst case (CW, saturated, 45 °C coolant), each QPD1022 dissipates {diss:.1f} W and its channel reaches {Tj:.0f} °C. That is far inside the datasheet's rating point (160 °C at 85 °C backside), mainly because the QFN's θJC is 6.2 °C/W. The QPD1022 paddle is soldered to an embedded copper **bridge coin** in the L5–L8 build-up; heat runs 3.2 mm sideways in the coin to a 2.0 × 3.5 mm copper boss exposed on L8 beside the package, which presses on a cold-plate pedestal through PTM7950. The GaAs dies sit on their own 1 mm coins the same way. The stack is 7.93 mm thick: 4.44 mm PCB + 0.04 mm PTM7950 + 3.45 mm aluminium cold plate with 1.5 mm liquid channels and milled pockets for the parts on L8.

| Path, per QPD1022 | R_th (°C/W) | Basis |
| --- | --- | --- |
| Channel → package paddle | {rth['theta_JC_datasheet']:.1f} | Qorvo datasheet θJC, CW, 7.6 W, 85 °C backside |
| Paddle → bridge coin (SAC305 reflow, 25 % voids allowed) | {rth['paddle_SAC305_to_coin']:.1f} | 1.7 × 1.7 mm paddle |
| Bridge coin, lateral 3.2 mm | {rth['bridge_coin_lateral']:.1f} | C1100, 3.5 mm wide × 0.80 mm thick, k = 390 W/m·K |
| Boss → cold-plate pedestal | {rth['boss_PTM7950_to_pedestal']:.1f} | PTM7950, 0.04 mm bond line, 8.5 W/m·K, 7 mm² |
| Pedestal spreading | {rth['pedestal_spreading']:.1f} | Al 6063 pedestal into the channel wall |
| **Total** | **{sy['Rtot']:.1f}** | Tch = 45 + 6 + {diss:.2f} × {sy['Rtot']:.1f} = {Tj:.0f} °C |

The bridge coin costs about 7 °C against a coin directly under the paddle, but it keeps L1–L4 (antenna and stripline feed) unbroken above the PA. The panel heat load is {sy['Q_panel']/1000:.2f} kW CW. Water–glycol at {sy['flow']:.1f} L/min with a 5 K rise removes the TDD-averaged load."""

S[9] = f"""## 10. Cost and size

At DigiKey's 100-piece prices the main panel items cost ${core:,.0f}. This now includes the 8-layer sequential-lamination board with embedded resistors and the 256 TRX input connectors ($2,048), which the first estimate left out. With the bias electronics, assembly consumables and thermal parts of Section 13 (≈ $4.6 k, estimate) the panel is ≈ ${total:,.0f}, down from ≈ $30 k for the TGF2933 design (−{100*(1-total/old_total):.0f} %). The panel is 581.2 × 581.2 mm (0.338 m²), the minimum allowed by λ/2 pitch at 8.4 GHz plus a 5 mm edge.

| Item | Basis | Cost (USD) |
| --- | --- | --- |
""" + '\n'.join(f"| {k.split(' @ ')[0] if ' @ ' in k else k} | {k.split(' @ ')[1] if ' @ ' in k else ''} | {v:,.0f} |" for k, v in cost.items()) + f"""
| **Total (main items)** |  | **{core:,.0f}** |

**Alternatives that were priced and rejected** (DigiKey, 100 pcs unless noted):

| Option | Per path | Why rejected |
| --- | --- | --- |
| TGF2933 die (previous final) | $50.18 | +$20.80 per path, needs AuSn + bond wires; θJC 16.7 °C/W |
| MACOM CGHV1F006S, 8 W DFN | ≈ €57 | Dearer than the QPD1022 |
| Qorvo CMD170P4 driver MMIC (30 dB, P1dB 28.3 dBm) instead of 3 GaAs dies | $53.41 | +$23.82 per path vs. the dies ($29.59) |
| Qorvo QPA2598 2.5 W GaN driver | $51.32 | Dearer than the dies |
| Qorvo CMD315C4 / CMD271P3 gain blocks | $33–74 | Too little power (P1dB 16.5–21 dBm) and still dearer |
| Qorvo TGA2627-SM | — | Discontinued |

The driver dies stay because no packaged X-band driver on DigiKey is cheaper per path. Volume pricing for 1,000+ panels would be far below the 100-piece prices; RFMW already lists the QPD1022 at $24.89 for 250 pcs."""

S[12] = f"""## 13. Bill of materials (real part numbers)

Every electrical part has a manufacturer part number. Custom mechanical parts (coins, cold plate, bus bars) are specified by material and size. Quantities are per panel.

| Function | Part | Qty / panel | Note |
| --- | --- | --- | --- |
| Final PA | Qorvo QPD1022SR, 3 × 3 mm QFN (DigiKey 2312-QPD1022SRCT-ND) | 256 | Section 2; reflow-soldered |
| Driver 3 | Qorvo QPD2060D (2312-QPD2060D-ND) | 256 | |
| Drivers 1–2 | Qorvo QPD2018D (2312-QPD2018D-ND) | 512 | |
| Antenna laminate | Rogers RO4730G3, 1.524 mm (0.060″), LoPro foil, Dk 3.0 | 2 cores | Stacked patch, L1–L2–L3 |
| RF laminates | Rogers RO4350B, 0.254 mm (10 mil) and 0.168 mm | 3 cores | L3–L4 and L4–L5 stripline, L7–L8 microstrip |
| Bonding | Rogers RO4450F bondply, 0.102 mm, Dk 3.52 | 3 plies | Sequential lamination: L2–L4 sub-stack first (buried probe vias), then L1 and L5–L8 |
| DC / bias layers | High-Tg FR4 (Tg ≥ 170 °C), 0.10 mm | 2 cores | L5–L6–L7 |
| Embedded resistors | Ohmega-Ply 25 µm NiP, 50 Ω/sq, on the L4 copper | 1,792 | 768 Wilkinson 100 Ω (3 per column) + 1,024 hybrid isolated-port 50 Ω |
| TRX input connector | Rosenberger 18S101-40ML5 Mini-SMP (SMPM) SMD jack (DigiKey 1868-1077-ND) | 256 | One per TX path, blind-mate to the TRX board |
| Power terminals | Würth REDCUBE SMT terminals, +20 V / GND | 128 | 8 per tile (4 × +20 V, 4 × GND), 16 blind vias each to L6 / L7 |
| DC blocks, RF bypass | Murata GJM1555C1H100GB01D 10 pF C0G 0402 (DigiKey 490-8077-1-ND); GJM1555C1H200GB01D 20 pF | 2,048 + 1,024 | High-Q GJM series |
| Stabiliser capacitors | Murata GJM1555C1H1R0BB01D, 2R2, 1R5 (1.0 / 2.2 / 1.5 pF) | 1,024 | 1.0 pF for the QPD1022 stage ({y[8]:.2f} pF optimum) |
| Thin-film RF resistors | Vishay FC0402E series: 50R0 (gate-bias line), 1001 (1 kΩ QPD2060D gate feed), 3000 (300 Ω stabiliser), 14R7, 10R0, 17R4 / 294R (3 dB input pad) | ≈ 3,600 | Rated to 40 GHz; the QPD1022 stage needs no series R (R0 = {y[6]:.1f} Ω) |
| Drain decoupling | Murata GRM155R71H104KE14D 100 nF, GRM21BR61E106KA73L 10 µF | 1,024 each | |
| Tile bulk capacitance | Panasonic 25SVPF180M 180 µF 25 V OS-CON | 64 | 4 per tile |
| Gate bias DACs | TI AFE20408 (8 DACs, negative range, fast TDD gate switches), VQFN-32 5 × 5 mm | 128 | 8 per tile: 64 gate lines (D1, D2, D3, PA per column), PA in closed-loop IDQ 50 mA |
| −5 V rail | ADI ADP5600 (inverter + LDO) | 16 | |
| 8 V rail for GaAs | TI LMR33640 (36 V in, 4 A) | 32 | 2 per tile: one per tile row, feeds that row's +8 V bus on L6 |
| Drain TDD switch | Vishay SiSS27DN P-MOSFET (−30 V, 5.6 mΩ) | 32 | 2 per tile |
| GaAs die attach | Indium Corp. AuLTRA ThInFORMS 80Au20Sn preform, 8.9 µm | 768 | GaAs dies only |
| QFN attach | SAC305 Type 4 no-clean solder paste (e.g. Indium 8.9HF), stencil 0.1 mm with windowed paddle | ≈ 30 g | 256 QPD1022 |
| Bond wire | 0.7 mil (18 µm) Au wire | ≈ 3,800 bonds | GaAs dies only |
| Heat spreaders | Cu C1100 embedded coins: 256 bridge coins 7.5 × 3.5 × 0.8 mm with an exposed boss (QPD1022), 768 die coins 1 × 1 mm | 1,024 | Made by the PCB fabricator |
| Thermal interface | Honeywell PTM7950 phase-change pad, 0.25 mm (≈ 0.04 mm bond line), 8.5 W/m·K | ≈ 0.34 m² | |
| Cold plate | Al 6063, vacuum-brazed, 3.45 mm, 1.5 mm channels, milled pockets and boss pedestals | 1 | Custom |
| Bus bars | Cu C110, tin-plated, 4 × 10 mm | 5 | Custom |
| Coolant | 50 / 50 water–propylene glycol, {sy['flow']:.1f} L/min | — | |

The added passives, bias, assembly and thermal parts cost roughly $4.6 k per panel (estimate; 256 fewer AuSn preforms than before), which brings the panel total to about ${total:,.0f}. Two values were rounded to the nearest available part: the QPD2060D stabiliser (9.3 → 10 Ω) and the QPD1022 stabiliser capacitor ({y[8]:.2f} → 1.0 pF). Stability should be re-checked once the vendor S-parameters of these exact parts are imported."""

json.dump({str(k): v for k, v in S.items()}, open('report4_sections.json', 'w'), ensure_ascii=False, indent=1)
print({k: len(v) for k, v in S.items()})
