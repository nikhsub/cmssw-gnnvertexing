#!/usr/bin/env python3
"""Validate opt-in D1 inference against a matched B0-only NanoAOD output.

Requires uproot and awkward. Run with files made from the same input and
configuration, with only enableD1Inference/saveD1Embeddings changed.
"""
import argparse
import math

try:
    import awkward as ak
    import uproot
except ImportError as exc:
    raise SystemExit("Install uproot and awkward to validate D1 ROOT outputs: %s" % exc)

D1_PREFIXES = ("D1SeederNode_", "D1SeederEmbedding_", "trackPair_d1Seeder", "Seed_d1")
D1_SINGLETONS = {"nD1SeederNode", "nD1SeederEmbedding"}
D1_EDGE_FIELDS = ("d1SeederLogit", "d1SeederScore", "d1SeederValid")
D1_SEED_FIELDS = ("d1Logit12", "d1Logit21", "d1Score12", "d1Score21", "d1Valid12", "d1Valid21",
                  "d1MeanLogit", "d1Score", "d1Valid")


def is_d1_branch(name):
    return name in D1_SINGLETONS or name.startswith(D1_PREFIXES)


def sigmoid(value):
    if value >= 0.0:
        return 1.0 / (1.0 + math.exp(-value))
    exp_value = math.exp(value)
    return exp_value / (1.0 + exp_value)


def close(actual, expected, where, atol=2.0e-6, rtol=2.0e-6):
    if not math.isfinite(actual) or not math.isclose(actual, expected, abs_tol=atol, rel_tol=rtol):
        raise AssertionError("%s: %r != %r" % (where, actual, expected))


def values(tree, branch):
    if branch not in tree.keys():
        raise AssertionError("Missing branch %s" % branch)
    return ak.to_list(tree[branch].array(library="ak"))


def branches(tree):
    return {key.split(";")[0] for key in tree.keys()}


def event_ids(tree):
    run = values(tree, "run")
    lumi = values(tree, "luminosityBlock")
    event = values(tree, "event")
    result = [(int(r), int(l), int(e)) for r, l, e in zip(run, lumi, event)]
    if len(result) != len(set(result)):
        raise AssertionError("Duplicate (run,lumi,event) identifiers")
    return result


def nested_equal(left, right):
    if isinstance(left, list) or isinstance(right, list):
        return (isinstance(left, list) and isinstance(right, list) and len(left) == len(right) and
                all(nested_equal(a, b) for a, b in zip(left, right)))
    if isinstance(left, float) and isinstance(right, float) and math.isnan(left) and math.isnan(right):
        return True
    return left == right


def validate_b0_unchanged(off_path, on_path):
    with uproot.open(off_path) as off_file, uproot.open(on_path) as on_file:
        off, on = off_file["Events"], on_file["Events"]
        off_names, on_names = branches(off), branches(on)
        if any(is_d1_branch(name) for name in off_names):
            raise AssertionError("B0-only reference output already contains D1 branches")
        missing = off_names - on_names
        if missing:
            raise AssertionError("D1-on file is missing pre-existing branches: %s" % sorted(missing)[:20])
        unexpected = {name for name in on_names - off_names if not is_d1_branch(name)}
        if unexpected:
            raise AssertionError("Unexpected D1-on-only branches: %s" % sorted(unexpected)[:20])
        off_ids, on_ids = event_ids(off), event_ids(on)
        if set(off_ids) != set(on_ids):
            raise AssertionError("D1-off/on event identities differ")
        on_row = {identity: row for row, identity in enumerate(on_ids)}
        common = sorted(off_names & on_names - {"run", "luminosityBlock", "event"})
        off_arrays = {name: values(off, name) for name in common}
        on_arrays = {name: values(on, name) for name in common}
        for off_row, identity in enumerate(off_ids):
            row = on_row[identity]
            for name in common:
                if not nested_equal(off_arrays[name][off_row], on_arrays[name][row]):
                    raise AssertionError("Pre-existing branch %s changed for event %s" % (name, identity))
        return on_ids


def validate_d1_file(path, expect_embeddings="auto"):
    with uproot.open(path) as source:
        tree = source["Events"]
        names = branches(tree)
        required = {"ntrack", "ntrackPair", "nSeed", "trackPair_trk1Idx", "trackPair_trk2Idx",
                    "Seed_edgeIdx12", "Seed_edgeIdx21", "Seed_trk1Idx", "Seed_trk2Idx",
                    "nD1SeederNode", "D1SeederNode_trackIdx", "D1SeederNode_valid",
                    "D1SeederNode_logit", "D1SeederNode_score"}
        required.update("trackPair_" + field for field in D1_EDGE_FIELDS)
        required.update("Seed_" + field for field in D1_SEED_FIELDS)
        missing = required - names
        if missing:
            raise AssertionError("D1 output is missing branches: %s" % sorted(missing))

        embedding_columns = {"D1SeederEmbedding_trackIdx", "D1SeederEmbedding_valid"} | {
            "D1SeederEmbedding_emb%d" % i for i in range(128)}
        present_embedding = embedding_columns & names
        if present_embedding and present_embedding != embedding_columns:
            raise AssertionError("D1 embedding table is only partially present")
        has_embeddings = present_embedding == embedding_columns
        if expect_embeddings == "yes" and not has_embeddings:
            raise AssertionError("D1 embeddings were requested but are absent")
        if expect_embeddings == "no" and has_embeddings:
            raise AssertionError("D1 embeddings were not requested but are present")
        if has_embeddings and "nD1SeederEmbedding" not in names:
            raise AssertionError("D1 embedding singleton row count is missing")

        ids = event_ids(tree)
        event_branches = {name: values(tree, name) for name in required | embedding_columns | {
            "nD1SeederNode", "nD1SeederEmbedding", "D1SeederNode_trackIdx", "D1SeederNode_valid",
            "D1SeederNode_logit", "D1SeederNode_score", "trackPair_trk1Idx", "trackPair_trk2Idx",
            "Seed_edgeIdx12", "Seed_edgeIdx21", "Seed_trk1Idx", "Seed_trk2Idx",
            "ntrack", "ntrackPair", "nSeed"} if name in names}
        for ev, identity in enumerate(ids):
            ntracks = int(event_branches["ntrack"][ev])
            npairs = int(event_branches["ntrackPair"][ev])
            nseeds = int(event_branches["nSeed"][ev])
            if int(event_branches["nD1SeederNode"][ev]) != ntracks:
                raise AssertionError("D1 node singleton count differs from filtered tracks for %s" % (identity,))
            node_idx = event_branches["D1SeederNode_trackIdx"][ev]
            node_valid = event_branches["D1SeederNode_valid"][ev]
            node_logit = event_branches["D1SeederNode_logit"][ev]
            node_score = event_branches["D1SeederNode_score"][ev]
            if not (len(node_idx) == len(node_valid) == len(node_logit) == len(node_score) == ntracks):
                raise AssertionError("D1 node rows do not align with filtered tracks for %s" % (identity,))
            if [int(i) for i in node_idx] != list(range(ntracks)):
                raise AssertionError("D1 node trackIdx is not original filtered-track row order for %s" % (identity,))
            for row, (ok, logit, score) in enumerate(zip(node_valid, node_logit, node_score)):
                if int(ok) not in (0, 1):
                    raise AssertionError("D1 node valid is not boolean for %s row %d" % (identity, row))
                if ok:
                    if not math.isfinite(logit) or not math.isfinite(score):
                        raise AssertionError("Valid D1 node has nonfinite output for %s row %d" % (identity, row))
                    close(score, sigmoid(logit), "D1 node sigmoid %s row %d" % (identity, row))
                elif logit != -1.0 or score != -1.0:
                    raise AssertionError("Invalid D1 node lacks -1 sentinels for %s row %d" % (identity, row))

            edge_fields = {field: event_branches["trackPair_" + field][ev] for field in D1_EDGE_FIELDS}
            if any(len(column) != npairs for column in edge_fields.values()):
                raise AssertionError("D1 edge rows do not align with trackPair for %s" % (identity,))
            if len(event_branches["trackPair_trk1Idx"][ev]) != npairs or len(event_branches["trackPair_trk2Idx"][ev]) != npairs:
                raise AssertionError("trackPair base rows malformed for %s" % (identity,))
            for row, (logit, score, ok) in enumerate(zip(edge_fields["d1SeederLogit"],
                                                          edge_fields["d1SeederScore"],
                                                          edge_fields["d1SeederValid"])):
                if int(ok) not in (0, 1):
                    raise AssertionError("D1 edge valid is not boolean for %s row %d" % (identity, row))
                if ok:
                    if not math.isfinite(logit) or not math.isfinite(score):
                        raise AssertionError("Valid D1 edge has nonfinite output for %s row %d" % (identity, row))
                    close(score, sigmoid(logit), "D1 edge sigmoid %s row %d" % (identity, row))
                elif logit != -1.0 or score != -1.0:
                    raise AssertionError("Invalid D1 edge lacks -1 sentinels for %s row %d" % (identity, row))

            seed_columns = {field: event_branches["Seed_" + field][ev] for field in D1_SEED_FIELDS}
            if any(len(column) != nseeds for column in seed_columns.values()):
                raise AssertionError("D1 Seed extension rows do not align with frozen B0 seeds for %s" % (identity,))
            idx12 = event_branches["Seed_edgeIdx12"][ev]
            idx21 = event_branches["Seed_edgeIdx21"][ev]
            seed_trk1 = event_branches["Seed_trk1Idx"][ev]
            seed_trk2 = event_branches["Seed_trk2Idx"][ev]
            if len(idx12) != nseeds or len(idx21) != nseeds:
                raise AssertionError("Frozen B0 edge references do not align with Seed rows for %s" % (identity,))
            for row in range(nseeds):
                ref12, ref21 = int(idx12[row]), int(idx21[row])
                if not (0 <= ref12 < npairs and 0 <= ref21 < npairs):
                    raise AssertionError("Frozen seed lacks reciprocal edge rows for %s row %d" % (identity, row))
                pair_trk1 = event_branches["trackPair_trk1Idx"][ev]
                pair_trk2 = event_branches["trackPair_trk2Idx"][ev]
                if (int(pair_trk1[ref12]) != int(seed_trk1[row]) or int(pair_trk2[ref12]) != int(seed_trk2[row]) or
                        int(pair_trk1[ref21]) != int(seed_trk2[row]) or int(pair_trk2[ref21]) != int(seed_trk1[row])):
                    raise AssertionError("Frozen seed edge references are not reciprocal trackPair rows for %s row %d" % (identity, row))
                for slot, edge_ref, logit_name, score_name, valid_name in (
                        (12, idx12[row], "d1Logit12", "d1Score12", "d1Valid12"),
                        (21, idx21[row], "d1Logit21", "d1Score21", "d1Valid21")):
                    logit = seed_columns[logit_name][row]
                    score = seed_columns[score_name][row]
                    ok = int(seed_columns[valid_name][row])
                    if ok not in (0, 1):
                        raise AssertionError("D1 Seed direction validity is not boolean for %s row %d" % (identity, row))
                    ref_valid = 0 <= int(edge_ref) < npairs
                    expected_direction_valid = (ref_valid and bool(edge_fields["d1SeederValid"][int(edge_ref)]) and
                                                math.isfinite(edge_fields["d1SeederLogit"][int(edge_ref)]))
                    if bool(ok) != expected_direction_valid:
                        raise AssertionError("D1 Seed direction flag disagrees with referenced edge validity %s row %d slot %d" %
                                             (identity, row, slot))
                    if ok:
                        if not ref_valid:
                            raise AssertionError("Valid D1 Seed direction has invalid B0 edge reference %s row %d" % (identity, row))
                        if not edge_fields["d1SeederValid"][int(edge_ref)]:
                            raise AssertionError("D1 Seed direction points to invalid D1 edge %s row %d" % (identity, row))
                        close(logit, edge_fields["d1SeederLogit"][int(edge_ref)],
                              "D1 reciprocal logit %s row %d slot %d" % (identity, row, slot), atol=0.0, rtol=0.0)
                        close(score, sigmoid(logit), "D1 Seed directional score %s row %d" % (identity, row))
                    elif logit != -1.0 or score != -1.0:
                        raise AssertionError("Invalid D1 Seed direction lacks -1 sentinels %s row %d" % (identity, row))
                both = bool(seed_columns["d1Valid12"][row] and seed_columns["d1Valid21"][row])
                aggregate_valid = int(seed_columns["d1Valid"][row])
                if aggregate_valid not in (0, 1) or bool(aggregate_valid) != both:
                    raise AssertionError("D1 aggregate validity disagrees with reciprocal edge flags %s row %d" % (identity, row))
                if aggregate_valid:
                    mean = 0.5 * (seed_columns["d1Logit12"][row] + seed_columns["d1Logit21"][row])
                    close(seed_columns["d1MeanLogit"][row], mean,
                          "D1 mean logit %s row %d" % (identity, row))
                    close(seed_columns["d1Score"][row], sigmoid(mean),
                          "D1 aggregate sigmoid %s row %d" % (identity, row))
                elif seed_columns["d1MeanLogit"][row] != -1.0 or seed_columns["d1Score"][row] != -1.0:
                    raise AssertionError("Invalid D1 aggregate lacks -1 sentinels %s row %d" % (identity, row))

            if npairs == 0 and any(node_valid):
                raise AssertionError("Empty graph produced valid D1 node outputs for %s" % (identity,))
            if has_embeddings:
                emb_idx = event_branches["D1SeederEmbedding_trackIdx"][ev]
                emb_valid = event_branches["D1SeederEmbedding_valid"][ev]
                if len(emb_idx) != ntracks or len(emb_valid) != ntracks or [int(i) for i in emb_idx] != list(range(ntracks)):
                    raise AssertionError("D1 embedding rows do not align with filtered tracks for %s" % (identity,))
                if int(event_branches["nD1SeederEmbedding"][ev]) != ntracks:
                    raise AssertionError("D1 embedding singleton count differs from filtered tracks for %s" % (identity,))
                for row, valid in enumerate(emb_valid):
                    values_row = [event_branches["D1SeederEmbedding_emb%d" % k][ev][row] for k in range(128)]
                    if valid:
                        if not all(math.isfinite(value) for value in values_row):
                            raise AssertionError("Valid D1 embedding contains nonfinite value %s row %d" % (identity, row))
                    elif any(value != -1.0 for value in values_row):
                        raise AssertionError("Invalid D1 embedding lacks -1 sentinels %s row %d" % (identity, row))
        return has_embeddings


def compare_embedding_toggle(first_path, second_path):
    with uproot.open(first_path) as f1, uproot.open(second_path) as f2:
        t1, t2 = f1["Events"], f2["Events"]
        names1, names2 = branches(t1), branches(t2)
        has1 = "D1SeederEmbedding_trackIdx" in names1
        has2 = "D1SeederEmbedding_trackIdx" in names2
        if has1 == has2:
            raise AssertionError("Embedding-toggle files must differ in saveD1Embeddings setting")
        embedding_names = {"nD1SeederEmbedding", "D1SeederEmbedding_trackIdx", "D1SeederEmbedding_valid"} | {
            "D1SeederEmbedding_emb%d" % i for i in range(128)}
        unexpected = {name for name in names1 ^ names2 if name not in embedding_names}
        if unexpected:
            raise AssertionError("Embedding toggle changed non-embedding branches: %s" % sorted(unexpected)[:20])
        ids1, ids2 = event_ids(t1), event_ids(t2)
        if set(ids1) != set(ids2):
            raise AssertionError("Embedding-toggle D1 files have different event identities")
        row2 = {identity: index for index, identity in enumerate(ids2)}
        compare_names = sorted((names1 & names2) - {"run", "luminosityBlock", "event"} - embedding_names)
        arrays1 = {name: values(t1, name) for name in compare_names}
        arrays2 = {name: values(t2, name) for name in compare_names}
        for i, identity in enumerate(ids1):
            j = row2[identity]
            for name in compare_names:
                if not nested_equal(arrays1[name][i], arrays2[name][j]):
                    raise AssertionError("D1 output %s changed when saveD1Embeddings toggled for %s" % (name, identity))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("b0_only", help="ROOT output made with enableD1Inference=False")
    parser.add_argument("d1_enabled", help="ROOT output made with enableD1Inference=True")
    parser.add_argument("--expect-embeddings", choices=("auto", "yes", "no"), default="auto")
    parser.add_argument("--embedding-toggle", help="optional second D1-on ROOT with opposite saveD1Embeddings setting")
    args = parser.parse_args()
    validate_b0_unchanged(args.b0_only, args.d1_enabled)
    primary_has_embeddings = validate_d1_file(args.d1_enabled, args.expect_embeddings)
    if args.embedding_toggle:
        validate_d1_file(args.embedding_toggle, "no" if primary_has_embeddings else "yes")
        compare_embedding_toggle(args.d1_enabled, args.embedding_toggle)
    print("Phase F D1 validation passed")


if __name__ == "__main__":
    main()
