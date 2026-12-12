"""System budgets for the real-part design (TGF2933 + QPD2060D + 2x QPD2018D per TX path)."""
import json, numpy as np
R = json.load(open('chain3.json')); rows = R['rows']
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

# thermal: TGF2933 datasheet theta_JC (die + 40-mil CuMo carrier, AuSn) ~15.0 C/W at 3.2 W -> interpolate
pd = np.array([1.6, 3.2, 4.8, 6.4]); th = np.array([14.4, 15.0, 15.8, 16.7])
th_jc = float(np.interp(diss_pa, pd, th))
Rth = dict(theta_JC_datasheet=th_jc, carrier_to_coin_solder=0.4, Cu_coin_1p5mm=0.9, coin_to_coldplate_TIM=1.2)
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
    'TGF2933 GaN die x256 @ $50.18 (DigiKey 2312-TGF2933-ND, 100 pc)': 256 * 50.18,
    'QPD2060D GaAs die x256 @ $11.21 (DigiKey 2312-QPD2060D-ND, 100 pc)': 256 * 11.21,
    'QPD2018D GaAs die x512 @ $9.19 (DigiKey 2312-QPD2018D-ND / RFMW, 100 pc)': 512 * 9.19,
    'Hybrid PCB 0.338 m2 incl. 1024 Cu coins/cavities @ $3,000/m2': PANEL**2 * 3000,
    'Chip caps, resistors, Wilkinson R, decoupling (~45 parts/path)': 256 * 45 * 0.08 + 256 * 1.5,
    'Chip-and-wire assembly (1,024 dies, ~6,100 bonds) + SMT + RF test': 1024 * 1.2 + 900,
    'Bias/sequencing (-5 V CP, 20->8 V buck, drain switch, DAC) x16 tiles': 16 * 14.0,
    'Al cold plate with brazed channels': 380.0, 'Cu bus bars, PSU interface': 60.0,
}
out = dict(rows=rows, P_ant_min=min(r['P_ant'] for r in rows), Pbus_path=Pbus_path, eff_band=eff_band, Pbus_panel=Pbus_panel,
           I_panel=I_panel, Prf_panel=Prf_panel, diss_pa=diss_pa, Rth=Rth, Rtot=Rtot, Tj=Tj, Q_panel=Q_panel, flow=flow, I_tile=I_tile,
           dV=dV, cost=cost, cost_total=sum(cost.values()), panel_mm=PANEL * 1e3, gaas_current_tile=16 * Pdc_drv / V_GAAS)
json.dump(out, open('system3.json', 'w'), indent=1)
for k, v in out.items():
    if k != 'rows': print(k, v)
