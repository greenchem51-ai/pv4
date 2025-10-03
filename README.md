
# PV Roof-PV Thermal & Performance Model (Advanced)

This repository implements a user-editable Python model that estimates **PV module temperature** and **relative electrical performance**
taking into account **roof surface temperature**, **roof coating SRI/albedo**, **air gap**, **roof material/pigmentation factors**, and **PV type** (monofacial or bifacial).

The model is inspired by publications such as:
- "Influence of Roofing Material Pigmentation on Heat Accumulation at PV Modules" and related roof-PV thermal studies.

## Features
- Physics-based steady-state energy balance to solve for PV module back-sheet temperature.
- Inputs you (the client) can change: roof temp, roof SRI/albedo, roof material/pigmentation factor, air gap, wind speed, PV type, bifaciality, module efficiency, temperature coefficient, irradiance, ambient temperature.
- Produces a CSV summary and comparison plot for black vs cool roof scenarios.
- Simple and transparent equations with comments — easy to extend.

## Quick use
Unzip, install requirements, and run the example:

```bash
pip install -r requirements.txt
python pv_model.py
```

Outputs (in the current folder):
- `comparison_results.csv` — numeric results
- `comparison.png` — figure comparing module temps and relative efficiencies
- `pv_model.log` — short run log of inputs and outputs

## Files
- `pv_model.py` — the main script (standalone)
- `run_example.py` — short wrapper demonstrating parameter changes (optional)
- `requirements.txt`
- `README.md`

## Notes on the model
This is a simplified steady-state model using an energy balance:
absorbed solar energy minus electrical output equals heat lost by convection, radiation, and conduction to the roof.
The model solves for module temperature by finding the steady-state root of the energy balance.

Constants and empirical coefficients are documented in the script and can be tuned to match experiments or literature.

License: MIT
