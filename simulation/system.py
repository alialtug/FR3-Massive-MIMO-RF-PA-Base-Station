"""system.py -- system-level budgets: power, efficiency, thermal, supply distribution (IR drop), cost, size.
Reads PA results from pa_results.json (written by pa_cascade.py)."""
import json, numpy as np

R = json.load(open('pa_results.json'))

N_ANT, N_IN = 1024, 256
D = 17.85e-3
PANEL = 4 * 8 * D + 2 * 5e-3
VDD = 28.0

# ---------- RF / DC power (worst-case band edge, CW at saturation) ----------
rows = R['rows']
wr = max(rows, key=lambda r: r['Pdc_path'])                  # worst-case (highest DC) frequency, used for thermal/supply
P_pa_out_W = 10**(wr['P_pa_out'] / 10) / 1000
Pdc_pa = wr['Pdc_pa']; Pdc_drv = wr['Pdc_drv']
P_ant_dBm = min(r['P_ant'] for r in rows)
Pdc_path = wr['Pdc_path']
eff_path = np.mean([r['PAE_path'] for r in rows]) / 100       # band-average TX-path PAE
Pdc_panel = N_IN * Pdc_path
Prf_panel = N_ANT * 10**(wr['P_ant'] / 10) / 1000
I_panel = Pdc_panel / VDD

# ---------- thermal ----------
duty = 0.75                                    # TDD DL share (e.g. DDDSU) -> average dissipation
diss_pa = Pdc_pa - P_pa_out_W + 10**(wr['P_pa_in'] / 10) / 1000
Rth = dict(junction_to_paddle=22.0,            # GaN-on-SiC 100 um, 4x40 um, Ag-sinter die attach (C/W)
           package_to_pcb=1.5,                 # QFN paddle solder
           via_farm_and_planes=6.0,            # 30 filled vias 0.25 mm + lateral spreading in L3/L6 Cu planes
           tim_to_coldplate=2.0)               # 0.15 mm gap pad (6 W/mK), ~15 mm2 footprint incl. pour
Rtot = sum(Rth.values())
T_cool = 45.0                                  # coolant inlet (C)
dT_plate = 6.0                                 # plate conduction + convection (liquid, h~4000 W/m2K)
Tj_peak = T_cool + dT_plate + diss_pa * Rtot   # CW worst case (no duty-cycle credit)
Q_panel = N_IN * (4 * diss_pa + Pdc_drv * 0.85)
flow_lpm = Q_panel * duty / (4180 * 5.0) * 60   # water-glycol ~ water, dT_coolant = 5 K

# ---------- supply distribution ----------
rho = 1.72e-8
I_tile = I_panel / 16
plane_t = 70e-6; Rsq = rho / plane_t
# tile: centre tap, current spread radially to 64 loads ~ uniform disc -> R_eff ~ Rsq/(8 pi) * ... use 2-rail model
L_rail, w_rail = 0.071, 0.030
R_rail = rho * L_rail / (plane_t * w_rail)
dV_tile = (I_tile / 4) * R_rail / 2            # 4 half-rails, distributed load -> /2
bus_cs = 3e-3 * 8e-3; L_bus = PANEL
R_bus = rho * L_bus / bus_cs
dV_bus = (I_panel / 4) * R_bus / 2
head_cs = 4e-3 * 10e-3
dV_head = I_panel * rho * (PANEL / 2) / head_cs / 2
dV_total = dV_tile + dV_bus + dV_head
# TDD burst: PA turns on in ~1 us -> local decoupling
C_tile = 4 * 220e-6
dV_burst = I_tile * 1e-6 / C_tile * 1.0

# ---------- cost (rough, volume 1k panels) ----------
die_pa_mm2, die_drv_mm2 = 2.2 * 1.3, 1.0 * 0.8
cost = {
    'PA MMIC GaN-on-SiC (die $0.55/mm2 + QFN 3x3 + test $0.9) x1024': 1024 * (die_pa_mm2 * 0.55 + 0.9),
    'Driver MMIC (die + QFN 2x2 + test) x256': 256 * (die_drv_mm2 * 0.55 + 0.6),
    'Hybrid PCB (2x RO4730G3 + FR4 + RO4350B, 7 layers) 0.34 m2 @ $2400/m2': PANEL**2 * 2400,
    'Passives (Wilkinson R, decaps, bias), connectors/interposers': 256 * 1.6 + 16 * 12,
    'Bias/sequencing (-5V charge pump, drain switch, DAC) x16 tiles': 16 * 9.0,
    'Al cold plate with brazed channels, machined pockets': 380.0,
    'Cu bus bars, PSU interface': 60.0,
    'Assembly + RF test (SMT 1.6k parts, x-ray, cal)': 650.0,
}
cost_total = sum(cost.values())

out = dict(P_ant_dBm=P_ant_dBm, Pdc_path=Pdc_path, eff_path=eff_path, Pdc_panel=Pdc_panel, Prf_panel=Prf_panel,
           I_panel=I_panel, diss_pa=diss_pa, Rth=Rth, Rtot=Rtot, Tj_peak=Tj_peak, Q_panel=Q_panel, flow_lpm=flow_lpm,
           I_tile=I_tile, dV_tile=dV_tile, dV_bus=dV_bus, dV_head=dV_head, dV_total=dV_total, dV_burst=dV_burst,
           cost=cost, cost_total=cost_total, panel_mm=PANEL * 1e3, area_m2=PANEL**2)
json.dump(out, open('system_results.json', 'w'), indent=1)
for k, v in out.items(): print(k, v)
