import numpy as np
from pathlib import Path
import sys
import emissions


## ===== Basic Method =====
"Exports results to a directory called 'Results_Basic' in the current working directory."


## ==== Advanced Method =====
"Exports results to a directory called 'Results_Advanced' in the current working directory."


def write_numerical(path, em):
    """Write numerical results to a text file."""
    lines = [
        # emissions for cruise and one year of ops
        ("Total fuel burn (kg)", em["fuel_kg_year"]),
        ("Total CO2 emissions (kg)", em["co2_kg_year"]),
        ("Total NOx emissions (kg)", em["nox_kg_year"]),
        ("Total nvPM number emissions", em["nvpm_number_year"]),
    ]
    with open(path, "w") as f:
        for label, value in lines:
            f.write(f"{label}: {value:.6e}\n")

def run(data_dir, method, out_dir):
    out_dir.mkdir(exist_ok=True)
    em = emissions.run(method)
    write_numerical(out_dir / "numerical.dat", em)
    print(f"{method}: wrote results to {out_dir / 'numerical.dat'}")

if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: python3 main.py path/to/data")
    data_dir = Path(sys.argv[1])
    run(data_dir, "basic", Path("Results_Basic"))
    run(data_dir, "advanced", Path("Results_Advanced"))

#def output(method, ):
#    if method == "basic":
#        output_dir = Path.cwd() / "Results_Basic"
#    elif method == "advanced":
#        output_dir = Path.cwd() / "Results_Advanced"
#    
#    return