"""A single deterministic simulated study supplies ten compatible case tables."""

from functools import lru_cache

import numpy as np

from .series_catalog import STUDIES
from .series_omics import clock, cotton, responses, soy

SEEDS = {
    "rice": 2981,
    "potato": 3145,
    "clock": 9604,
    "soy": 4521,
    "cotton": 1308,
    "wheat": 2038,
    "sorghum": 1922,
    "pine": 1909,
    "tomato": 2452,
    "canola": 9904,
    "bean": 6327,
    "maize": 6175,
    "tea": 8741,
    "cabbage": 7300,
    "pepper": 9004,
}


@lru_cache(maxsize=4)
def series_tables(study):
    rng = np.random.default_rng(SEEDS[study])
    if study in ("rice", "potato"):
        data = responses(study, rng)
    elif study in ("clock", "cotton", "soy"):
        data = {"clock": clock, "cotton": cotton, "soy": soy}[study](rng)
    elif study in ("tomato", "wheat", "sorghum", "pine"):
        from .series_traits import phenotypes

        data = phenotypes(study, rng)
    else:
        from .series_genomes import genomic_data

        data = genomic_data(study, rng)
    if set(data) != {step[0] for step in STUDIES[study][-1]}:
        raise ValueError(f"Unexpected chart coverage in {study}.")
    # Cache text, never editable DataFrames. Preserve very small probabilities.
    return {
        k: v.to_csv(sep="\t", index=False, lineterminator="\n", float_format="%.12g") for k, v in data.items()
    }
