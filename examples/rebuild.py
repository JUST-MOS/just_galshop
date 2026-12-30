from pathlib import Path
from galshop import Pipeline

if __name__ == "__main__":
    # rebuild.yaml sets the changing dust law; run sfh then sed.
    with Pipeline(Path(__file__).parent / "rebuild.yaml") as p:
        p.sfh()
        p.sed()
