
# HPPC ECM Parameter Extraction (MATLAB) — Molicel P28A

This is a **minimal MATLAB project** to extract **Equivalent Circuit Model (ECM)** parameters from **Hybrid Pulse Power Characterization (HPPC)** data.

**Cell:** Molicel P28A (2.8 Ah), room temp (~25 °C).  
**Data:** `data/P28A_HPPC_25C.csv` (synthetic HPPC pulses generated from public specs to demo the pipeline).

## How to run
```matlab
cd scripts
batterymodel_run       % select ../data/P28A_HPPC_25C.csv
```

Outputs (plots + parameters) are saved to `results/`.

---

## Files
- `scripts/batterymodel_run.m` — entry point
- `scripts/parameterization_direct.m` — direct fit from time-domain pulses
- `scripts/functions/*` — ECM model + optimization helpers
- `data/P28A_HPPC_25C.csv` — sample HPPC dataset (−7 A, 10 s pulses, 30 s rest)
- `results/` — populated after a run

---

**Note:** Replace the CSV with your own HPPC capture when available.
