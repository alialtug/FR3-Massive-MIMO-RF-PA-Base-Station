"""System budgets for the cost-reduced design v4 (QPD1022 QFN + QPD2060D + 2x QPD2018D per TX path)."""
import json, numpy as np
R = json.load(open('chain4.json')); rows = R['rows']
N_IN, N_ANT = 256, 1024
D = 17.85e-3; PANEL = 4 * 8 * D + 2 * 5e-3
V_BUS, V_GAAS, ETA_BUCK = 20.0, 8.0, 0.92

wr = max(rows, key=lambda r: r['Pdc_path'])
Pdc_pa, Pdc_drv = wr['Pdc_pa'], wr['Pdc_drv']               # drivers at 8 V (from local buck)
Pbus_path = Pdc_pa + Pdc_drv / ETA_BUCK
P_pa_out = 10**(wr['P_pa'] / 10) / 1000
diss_pa = Pdc_pa - P_pa_out + 10**(wr['P_pa_in'] / 10) / 1000
eff_band = np.mean([100 * 4 * 10**(r['P_ant'] / 10) / 1000 / (r['Pdc_pa'] + r['Pdc_drv'] / ETA_BUCK) for r in rows])
Pbus_panel = N_IN * Pbus_path; I_panel = Pbus_panel / V_BUS
Prf_panel = N_ANT * 10**(wr['P_ant'] / 10) / 1000

# thermal: QPD1022 datasheet theta_JC = 6.2 C/W (CW, 85 C back side, 7.6 W) -- channel to package paddle
th_jc = 6.2
# v4.1 layout: paddle on an embedded Cu bridge coin (in the L5-L8 build-up); heat flows laterally 3.2 mm to a Cu boss exposed
# on L8 beside the QFN, which presses on a cold-plate pedestal through PTM7950 (0.04 mm, 8.5 W/mK)
k_cu = 390.0
R_bridge = 3.2e-3 / (k_cu * 3.5e-3 * 0.80e-3)            # lateral conduction, 3.5 mm wide x 0.80 mm thick coin
R_tim = 0.04e-3 / (8.5 * 2.0e-3 * 3.5e-3)                # boss 2.0 x 3.5 mm
Rth = dict(theta_JC_datasheet=th_jc, paddle_SAC305_to_coin=0.6, bridge_coin_lateral=R_bridge, boss_PTM7950_to_pedestal=R_tim,
           pedestal_spreading=0.4)
Rtot = sum(Rth.values())
T_cool, dT_plate = 45.0, 6.0
Tj = T_cool + dT_plate + diss_pa * Rtot
Q_panel = N_IN * (diss_pa + Pdc_drv / ETA_BUCK * 0.85)
flow = Q_panel * 0.75 / (4180 * 5) * 60

# supply distribution (20 V bus, same copper as before)
rho = 1.72e-8
I_tile = I_panel / 16
dV = (I_tile / 4) * rho * 0.071 / (70e-6 * 0.03) / 2 + (I_panel / 4) * rho * PANEL / (3e-3 * 8e-3) / 2 + I_panel * rho * (PANEL / 2) / (4e-3 * 10e-3) / 2

# cost at DigiKey/RFMW 100-piece prices (Dec 2026 web listings)
cost = {
    'QPD1022SR GaN 3x3 QFN x256 @ $29.375 (DigiKey 2312-QPD1022SRCT-ND, 100 pc)': 256 * 29.375,
    'QPD2060D GaAs die x256 @ $11.21 (DigiKey 2312-QPD2060D-ND, 100 pc)': 256 * 11.21,
    'QPD2018D GaAs die x512 @ $9.19 (DigiKey 2312-QPD2018D-ND / RFMW, 100 pc)': 512 * 9.19,
    'Hybrid 8-layer PCB 0.338 m2 incl. 768 die cavities + 256 embedded bridge coins @ $2,800/m2': PANEL**2 * 2800,
    'Sequential lamination (buried In1-In3 / In2-In3, blind L8-In3/In5/In6) adder, est.': 250.0,
    'Ohmega-Ply embedded thin-film resistor layer (In3, 1792 resistors), est.': 250.0,
    'Rosenberger 18S101-40ML5 Mini-SMP (SMPM) SMD jack x256 @ $8.00 (DigiKey 1868-1077-ND)': 256 * 8.00,
    'Chip caps, resistors, decoupling (~40 parts/path; Wilkinson/hybrid R now embedded)': 256 * 40 * 0.08 + 256 * 1.5,
    'PTM7950 TIM pads + Wurth REDCUBE SMT power terminals (128)': 40.0 + 128 * 2.2,
    'Chip-and-wire assembly (768 GaAs dies, ~3,800 bonds) + reflow SMT incl. 256 QFN + RF test': 768 * 1.2 + 900,
    'Bias/sequencing (-5 V CP, 20->8 V buck, drain switch, DAC) x16 tiles': 16 * 14.0,
    'Al cold plate with brazed channels': 380.0, 'Cu bus bars, PSU interface': 60.0,
}
out = dict(rows=rows, P_ant_min=min(r['P_ant'] for r in rows), Pbus_path=Pbus_path, eff_band=eff_band, Pbus_panel=Pbus_panel,
           I_panel=I_panel, Prf_panel=Prf_panel, diss_pa=diss_pa, Rth=Rth, Rtot=Rtot, Tj=Tj, Q_panel=Q_panel, flow=flow, I_tile=I_tile,
           dV=dV, cost=cost, cost_total=sum(cost.values()), panel_mm=PANEL * 1e3, gaas_current_tile=16 * Pdc_drv / V_GAAS)
json.dump(out, open('system4.json', 'w'), indent=1)
for k, v in out.items():
    if k != 'rows': print(k, v)
