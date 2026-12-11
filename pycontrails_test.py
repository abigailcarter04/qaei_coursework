import pathlib
import pandas as pd
import pycontrails

root = pathlib.Path(pycontrails.__file__).parent
matches = list(root.rglob("ps-aircraft-params*.csv"))
print(matches)

df = pd.read_csv(matches[0])
print(df.columns.tolist())      # see what the columns are called
print(len(df), "aircraft")
print(df[["ICAO", "Manufacturer", "Type"]]
      .sort_values("ICAO")
      .to_string(index=False))