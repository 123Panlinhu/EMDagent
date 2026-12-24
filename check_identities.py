"""Optional audit of Supplementary Tables 19c and 21 with RDKit 2026.09.2.

This checks identities in the two public result files. It cannot independently
check membership in unreleased training data or establish literature novelty.
"""
from collections import Counter, defaultdict
from functools import lru_cache

from rdkit import Chem, rdBase

from paper_analysis import read, check


@lru_cache(None)
def standard_key(smiles):
    mol = Chem.MolFromSmiles(smiles)
    check(mol is not None, "Unparseable archived structure")
    value = Chem.MolToInchiKey(mol)
    check(len(value) == 27, "Missing standard InChIKey")
    return value


def identity(r):
    return standard_key(r["canonical_smiles"])


def stricter(r):
    if r["task"] == "H":
        return float(r["density_lower90_g_cm3"]) > 1.90 and float(r["detonation_velocity_lower90_m_s"]) > 9000
    return float(r["density_lower90_g_cm3"]) > 1.80 and float(r["decomposition_lower90_degC"]) > 300


def scaffold(r):
    return r["murcko_scaffold_smiles"] if r["group_type"] == "cyclic" else ""


def main():
    print("RDKit", rdBase.rdkitVersion)
    if rdBase.rdkitVersion != "2026.09.2":
        print("Warning: the SI used 2026.09.2. Check any differences using that version.")
    matched = read("benchmark/fig2a_qualified_records.csv")
    long = read("qualified_candidates.csv")
    by_id = {r["candidate_code"]: r for r in long}
    for a in read("supplement/table21a.csv"):
        source = matched if a["search"] == "EMDagent benchmark" else long
        sub = [x for x in source if a["task"] in (x["task"], "Both")]
        actual = [len(sub), len({r["canonical_smiles"] for r in sub}), len({identity(r) for r in sub})]
        check(actual == [int(a[x]) for x in ["records", "distinct_smiles", "standard_keys"]],
              ("Table 21a", a["search"], a["task"], actual))
    check(len({(r["task"], r["seed_index"], identity(r)) for r in matched}) == 2997,
          "within-run key count")
    matches = read("supplement/table19c.csv")
    key_flags = {}
    for r in matches:
        key = identity(by_id[r["candidate_code"]])
        check(key == identity(by_id[r["identity_anchor_among_20"]]), "identity anchor")
        flag = int(r["standard_key_in_reference"])
        check(key_flags.setdefault(key, flag) == flag, "conflicting collection label")
    check((len(matches), len(key_flags), sum(key_flags.values())) == (20, 18, 13), "19c")
    external = {k for k, v in key_flags.items() if not v}
    check(not external.intersection(map(identity, matched)), "matches in benchmark")
    check({identity(by_id[x["candidate_code"]]) for x in read("supplement/five_benchmark.csv")}
          == external, "benchmark comparison by candidate")
    by_task = {t: {identity(r) for r in long if r["task"] == t} for t in "HT"}
    check(not by_task["H"] & by_task["T"], "H and T key overlap")
    unique = {}
    families = defaultdict(set)
    for r in sorted(long, key=lambda x: (int(x["first_seen_round"]), x["candidate_code"])):
        unique.setdefault((r["task"], identity(r)), r)
        families[identity(r)].add(scaffold(r))
    check(sum(len(x) > 1 for x in families.values()) == 23, "multi-scaffold keys")
    screens = {"Original screen": long, "First per standard key": list(unique.values()),
               "Both lower limits": [r for r in long if stricter(r)]}
    for a in read("supplement/table21b.csv"):
        data = screens[a["counting_or_screening_rule"]]
        groups = {t: Counter(scaffold(r) for r in data if r["task"] == t) for t in "HT"}
        g = groups[a["task"]]
        shared = len((set(groups["H"]) & set(groups["T"])) - {""})
        actual = [sum(g.values()), g[""], len(set(g)-{""}),
                  sum(size >= 2 for k, size in g.items() if k), shared]
        check(actual == [int(a[x]) for x in ["records", "acyclic", "cyclic_scaffolds",
                                              "multiple_members", "shared_scaffolds"]],
              ("Table 21b", a["counting_or_screening_rule"], a["task"], actual))
    print("Verified 20 matched records, 18 standard keys, 13 with reference flags and five without.")
    print("Verified the 2,998 benchmark rows and 4,246 extended records against Tables 21a,b.")


if __name__ == "__main__":
    main()
