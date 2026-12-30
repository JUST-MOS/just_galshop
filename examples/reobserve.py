from pathlib import Path
from galshop import Pipeline, reobserve

if __name__ == "__main__":
    here = Path(__file__).parent
    with Pipeline(here / "quickstart" / "config.yaml") as p:
        p.auto()
        cat = p.catalog()
    # Reobserve catalog through demo filter; returns gala_id and m_demo arrays.
    new = reobserve(cat, here / "other.yaml")
    print(new["gala_id"][:3], new["m_demo"][:3])
