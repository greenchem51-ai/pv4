
import importlib.util
import pathlib, sys
import pandas as pd

# Force load pv_model from same directory
spec = importlib.util.spec_from_file_location("pv_model", pathlib.Path(__file__).parent / "pv_model.py")
pv_model = importlib.util.module_from_spec(spec)
sys.modules["pv_model"] = pv_model
spec.loader.exec_module(pv_model)

run_case = pv_model.run_case

# Example: client can modify these values
cases = [
    ("Black example", 78.0, 0.05, "metal_box", False),
    ("Cool example", 38.0, 0.45, "TiO2", False)
]

results = []
for name, T_roof, albedo, pigment, bifacial in cases:
    res = run_case(name, T_roof, albedo, pigment=pigment, is_bifacial=bifacial)
    results.append(res)

df = pd.DataFrame(results)
print(df[['case','T_roof_input_C','T_module_C','eta_at_T_fraction','irradiance_gain']])
df.to_csv('example_run.csv', index=False)
