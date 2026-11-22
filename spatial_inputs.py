"""Read the recorded marker definitions and reconcile observation-column names."""
import json
from pathlib import Path


def read_marker_dictionary(path):
    with Path(path).open(encoding="utf-8-sig") as handle:
        groups = json.load(handle)
    if not isinstance(groups, dict) or not groups:
        raise ValueError(f"{path}: expected a nonempty object mapping annotation labels to gene lists")
    for label, genes in groups.items():
        if (not label.strip() or not isinstance(genes, list) or not genes
                or not all(isinstance(g, str) and g.strip() for g in genes)):
            raise ValueError(f"{path}: invalid marker list for {label!r}")
    return groups


def observation_column(obs, canonical, alias, alternatives=()):
    keys = [key for key in (canonical, alias) if key in obs]
    if not keys:
        keys = [key for key in alternatives if key in obs][:1]
    if not keys:
        raise KeyError(f"Missing {canonical!r} (accepted names: {', '.join((canonical, alias, *alternatives))})")
    values = obs[keys[0]].astype("string")
    if values.isna().any() or values.str.strip().eq("").any():
        raise ValueError(f"Empty observation labels in {keys[0]!r}")
    for key in keys[1:]:
        other = obs[key].astype("string")
        if other.isna().any() or not values.eq(other).fillna(False).all():
            raise ValueError(f"Conflicting observation columns {keys[0]!r} and {key!r}; inspect the archived labels")
    return keys[0]


def sample_column(obs):
    return observation_column(obs, "sample_name", "sample")


def cell_column(obs, alternatives=()):
    return observation_column(obs, "cell_type_individual", "cell_type", alternatives)

