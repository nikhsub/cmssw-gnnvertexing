#!/usr/bin/env python3
"""Check opt-in UParT table contents and invariance of the existing output."""
import argparse
import math
import numbers
import sys

try:
    import awkward as ak
    import uproot
except ImportError as exc:
    raise SystemExit("validate_upart_inference.py requires uproot and awkward") from exc


def load(path):
    with uproot.open(path) as root_file:
        tree = root_file["Events"]
        names = set(tree.keys())
        arrays = tree.arrays(library="ak")
        return names, arrays


def equal_values(left, right):
    def equal(a, b):
        if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
            return len(a) == len(b) and all(equal(x, y) for x, y in zip(a, b))
        if isinstance(a, numbers.Real) and isinstance(b, numbers.Real):
            if math.isnan(float(a)) and math.isnan(float(b)):
                return True
        return a == b

    return equal(ak.to_list(left), ak.to_list(right))


def validate_off_on(off_path, on_path):
    off_names, off = load(off_path)
    on_names, on = load(on_path)
    if len(off["event"]) != len(on["event"]):
        raise AssertionError("off/on event counts differ")
    for identity in ("run", "luminosityBlock", "event"):
        if identity not in off_names or identity not in on_names:
            raise AssertionError("missing event identity branch " + identity)
        if not equal_values(off[identity], on[identity]):
            raise AssertionError("off/on event identity differs: " + identity)

    u_part_names = {name for name in on_names if name.startswith("UParTJet_")}
    source_names = {name for name in on_names if name.startswith("UParTSourceJet_")}
    count_name = "nUParTJet"
    source_count_name = "nUParTSourceJet"
    if not u_part_names or count_name not in on_names:
        raise AssertionError("UParTJet table or count branch is missing")
    if not source_names or source_count_name not in on_names:
        raise AssertionError("UParTSourceJet identity table or count branch is missing")
    if (count_name in off_names or source_count_name in off_names or
            any(name.startswith(("UParTJet_", "UParTSourceJet_")) for name in off_names)):
        raise AssertionError("UParT branches unexpectedly exist in UParT-off output")

    # Every legacy branch must be bitwise-equivalent event by event.
    u_part_counts = {count_name, source_count_name}
    legacy_off = off_names - u_part_counts - {
        n for n in off_names if n.startswith(("UParTJet_", "UParTSourceJet_"))
    }
    legacy_on = on_names - u_part_counts - {
        n for n in on_names if n.startswith(("UParTJet_", "UParTSourceJet_"))
    }
    if legacy_off != legacy_on:
        raise AssertionError("pre-existing branch sets differ between UParT-off/on outputs")
    for name in sorted(legacy_off):
        if not equal_values(off[name], on[name]):
            raise AssertionError("pre-existing branch changed with UParT enabled: " + name)

    required = {
        "pt", "eta", "phi", "mass", "jetIdx", "jetIdxValid",
        "hadronFlavour", "partonFlavour", "isB", "isC", "isLight",
        "isGluon", "isUDS", "genJetPt", "genJetEta", "genJetPhi",
        "genJetMass", "hasGenJet", "genJetIdx", "genJetIdxValid",
        "probb", "probbb", "problepb", "probc", "probs", "probu",
        "probd", "probg", "probele", "probmu", "probtaup1h0p",
        "probtaup1h1p", "probtaup1h2p", "probtaup3h0p", "probtaup3h1p",
        "probtaum1h0p", "probtaum1h1p", "probtaum1h2p", "probtaum3h0p",
        "probtaum3h1p", "ptcorr", "ptreshigh", "ptreslow", "ptnu",
        "probemudata", "probemumc", "probdimudata", "probdimumc",
        "probmutaudata", "probmutaumc", "BvsAll", "CvsL", "CvsB",
        "QvsG", "SvsUDG", "SvsBC", "TauVsJet", "TauVsEle", "TauVsMu",
    }
    missing = {"UParTJet_" + field for field in required} - u_part_names
    if missing:
        raise AssertionError("missing UParT table columns: " + ", ".join(sorted(missing)))
    source_required = {
        "UParTSourceJet_sourceIdx", "UParTSourceJet_pt", "UParTSourceJet_eta",
        "UParTSourceJet_phi", "UParTSourceJet_mass",
    }
    missing_source = source_required - source_names
    if missing_source:
        raise AssertionError("missing source identity columns: " + ", ".join(sorted(missing_source)))

    for event_idx, (count, source_count) in enumerate(zip(
            ak.to_list(on[count_name]), ak.to_list(on[source_count_name]))):
        source_indices = ak.to_list(on["UParTSourceJet_sourceIdx"][event_idx])
        if len(source_indices) != source_count:
            raise AssertionError(f"event {event_idx}: source index table length differs from {source_count_name}")
        if source_indices != list(range(source_count)):
            raise AssertionError(f"event {event_idx}: source indices do not correspond to source collection order")
        source_index_set = set(source_indices)
        rows = {}
        for name in u_part_names:
            field = name[len("UParTJet_"):]
            values = ak.to_list(on[name][event_idx])
            rows[field] = values
            if len(values) != count:
                raise AssertionError(f"event {event_idx}: {name} row count differs from {count_name}")
        if count == 0:
            continue
        if (len(set(rows["jetIdx"])) != count or not all(rows["jetIdxValid"]) or
                any(idx not in source_index_set for idx in rows["jetIdx"])):
            raise AssertionError(f"event {event_idx}: invalid or duplicate source jet identity")
        for field in (required - {
            "jetIdx", "jetIdxValid", "hadronFlavour", "partonFlavour",
            "isB", "isC", "isLight", "isGluon", "isUDS", "hasGenJet",
            "genJetIdxValid",
        }):
            for value in rows[field]:
                if not math.isfinite(float(value)):
                    raise AssertionError(f"event {event_idx}: nonfinite UParTJet_{field}")
        for pt, eta in zip(rows["pt"], rows["eta"]):
            if not (pt > 2.0 and abs(eta) < 2.5):
                raise AssertionError(f"event {event_idx}: jet violates source table pT/eta cut")
        for has_gen, idx_valid, idx in zip(rows["hasGenJet"], rows["genJetIdxValid"], rows["genJetIdx"]):
            if bool(has_gen) != bool(idx_valid):
                raise AssertionError(f"event {event_idx}: gen-jet validity flags disagree")
            if (idx >= 0) != bool(idx_valid):
                raise AssertionError(f"event {event_idx}: genJetIdx sentinel disagrees with validity")
        for valid, idx in zip(rows["jetIdxValid"], rows["jetIdx"]):
            if (idx >= 0) != bool(valid):
                raise AssertionError(f"event {event_idx}: jetIdx sentinel disagrees with validity")

    print(f"validated {len(on['event'])} events: legacy outputs unchanged; UParT rows and scores valid")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("upart_off_root")
    parser.add_argument("upart_on_root")
    args = parser.parse_args()
    try:
        validate_off_on(args.upart_off_root, args.upart_on_root)
    except AssertionError as exc:
        print("VALIDATION FAILED:", exc, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
