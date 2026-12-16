#!/usr/bin/env python3
"""Integrity checks for Phase E generator Higgs/charm NanoAOD tables."""
import argparse
import math

import awkward as ak
import uproot


def cols(tree, table, names):
    out = {}
    for name in names:
        branch = f"{table}_{name}"
        if branch not in tree.keys():
            raise AssertionError(f"Missing output branch: {branch}")
        out[name] = ak.to_list(tree[branch].array(library="ak"))
    return out


def optional_cols(tree, table, names, nevents):
    branches = [f"{table}_{name}" for name in names.split()]
    present = [branch in tree.keys() for branch in branches]
    if not any(present):
        return {name: [[] for _ in range(nevents)] for name in names.split()}
    if not all(present):
        raise AssertionError(f"Incomplete optional table {table}")
    return cols(tree, table, names.split())


def singleton_cols(tree, table, names):
    result = cols(tree, table, names.split())
    for name, values in result.items():
        normalized = []
        for event, value in enumerate(values):
            if isinstance(value, list):
                if len(value) != 1:
                    raise AssertionError(f"Expected singleton {table}_{name} in event {event}")
                value = value[0]
            normalized.append(value)
        result[name] = normalized
    return result


def nrows(table):
    if not table:
        return 0
    return len(next(iter(table.values())))


def refs(values, upper, label, allow_missing=True):
    for i, value in enumerate(values):
        if allow_missing and value == -1:
            continue
        if value < 0 or value >= upper:
            raise AssertionError(f"{label}[{i}]={value} outside [0,{upper})")


def finite_p4(table, prefix, valid):
    for i, is_valid in enumerate(valid):
        values = [table[f"{prefix}{c}"][i]
                  for c in ("Px", "Py", "Pz", "Energy")]
        if is_valid:
            if not all(math.isfinite(x) for x in values):
                raise AssertionError(f"non-finite valid {prefix} p4 row {i}")
        elif any(x != -9999 for x in values):
            raise AssertionError(f"invalid {prefix} p4 lacks -9999 sentinel row {i}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root_file")
    ap.add_argument("--max-events", type=int, default=None)
    args = ap.parse_args()
    with uproot.open(args.root_file) as root:
        tree = root["Events"]
        tables = {
            "GenHiggs": cols(tree, "GenHiggs", "genPartIdx firstCopyGenPartIdx lastCopyGenPartIdx motherGenPartIdx p4Valid px py pz energy mass ancestryValid copyChainAmbiguous".split()),
            "GenZ": cols(tree, "GenZ", "genPartIdx firstCopyGenPartIdx lastCopyGenPartIdx motherGenPartIdx higgsIdx nHiggsAncestors higgsAncestryValid higgsAncestryAmbiguous p4Valid px py pz energy mass decayClass directTauPair hasTauElectron hasTauMuon".split()),
            "GenLepton": cols(tree, "GenLepton", "genPartIdx firstCopyGenPartIdx lastCopyGenPartIdx motherGenPartIdx zIdx higgsIdx tauAncestorGenPartIdx pdgId charge decayClass p4Valid dressedP4Valid ancestryValid ancestryAmbiguous nDressedPhotons dressingAmbiguous barePx barePy barePz bareEnergy dressedPx dressedPy dressedPz dressedEnergy".split()),
            "GenLeptonZLink": cols(tree, "GenLeptonZLink", "genLeptonIdx genZIdx tauAncestorGenPartIdx ancestryAmbiguous".split()),
            "GenAssociatedCharm": cols(tree, "GenAssociatedCharm", "genPartIdx firstCopyGenPartIdx lastCopyGenPartIdx motherGenPartIdx daughterGenPartIdx pdgId p4Valid ancestryValid ancestryAmbiguous copyChainAmbiguous descendantLinksValid higgsIdx nHiggsAncestors bottomAncestorGenPartIdx nBottomAncestors commonHiggsProductionAncestorGenPartIdx hasCommonHiggsProductionAncestor isAssociatedProductionCandidate".split()),
            "GenCharmHadron": cols(tree, "GenCharmHadron", "genPartIdx firstCopyGenPartIdx lastCopyGenPartIdx pdgId p4Valid ancestryValid ancestryAmbiguous bottomAncestorGenPartIdx fromBottom nBottomAncestors nHiggsAncestors gvIdx nGVMatches gvMatchAmbiguous".split()),
            "GenCharmAncestry": cols(tree, "GenCharmAncestry", "genCharmIdx genCharmHadronIdx gvIdx associationStatus fromBottom ancestryAmbiguous".split()),
            "GenCharmRelations": cols(tree, "GenCharmRelations", "genCharmIdx genPartIdx relationType relationIndex".split()),
            "GenCharmTrackLink": cols(tree, "GenCharmTrackLink", "genCharmIdx genCharmHadronIdx gvIdx gvDaughterIdx genPartIdx trackIdx".split()),
            "GenCharmSeedLink": cols(tree, "GenCharmSeedLink", "genCharmIdx genCharmHadronIdx gvIdx gvDaughterIdx trackIdx seedIdx seedTrackSlot".split()),
            "GenRecoLeptonMatch": cols(tree, "GenRecoLeptonMatch", "recoHiggsIdx recoLeptonIdx genLeptonIdx genPartIdx genZIdx matchValid matchAmbiguous tauMediated nGenOptions nRecoOptions deltaR relativePtDifference".split()),
            "GenHiggsSummary": singleton_cols(tree, "GenHiggsSummary", "inputMissingMask genInputValid recoInputValid gvInputValid gvDaughtersInputValid gvTrackMatchInputValid seedInputValid nGenParticles nGenHiggs nGenZ nGenLepton nGenAssociatedCharm nGenCharmHadron nGenCharmAncestry nGenCharmTrackLink nGenCharmSeedLink nGenRecoLeptonMatch".split()),
        }
        base = {
            "GVTable": cols(tree, "GVTable", "genPartIdx".split()),
            "GVDaughters": cols(tree, "GVDaughters", "genPartIdx hadronIndex trkIdx".split()),
            "Seed": cols(tree, "Seed", "trk1Idx trk2Idx".split()),
            "track": cols(tree, "track", "pt".split()),
            "CtxHiggs": optional_cols(tree, "CtxHiggs", "isBest z1Idx z2Idx", tree.num_entries),
            "CtxZ": optional_cols(tree, "CtxZ", "lepton1Idx lepton2Idx", tree.num_entries),
            "CtxLepton": optional_cols(tree, "CtxLepton", "pdgId charge validP4 barePx barePy barePz bareEnergy", tree.num_entries),
        }
        nevents = tree.num_entries if args.max_events is None else min(tree.num_entries, args.max_events)
        totals = {name: 0 for name in tables}
        for ev in range(nevents):
            t = {name: {col: values[ev] for col, values in table.items()}
                 for name, table in tables.items()}
            b = {name: {col: values[ev] for col, values in table.items()}
                 for name, table in base.items()}
            summary = t["GenHiggsSummary"]
            for table, field, count in (("GenHiggs", "nGenHiggs", "GenHiggs"),
                                        ("GenZ", "nGenZ", "GenZ"),
                                        ("GenLepton", "nGenLepton", "GenLepton"),
                                        ("GenAssociatedCharm", "nGenAssociatedCharm", "GenAssociatedCharm"),
                                        ("GenCharmHadron", "nGenCharmHadron", "GenCharmHadron"),
                                        ("GenCharmAncestry", "nGenCharmAncestry", "GenCharmAncestry"),
                                        ("GenCharmTrackLink", "nGenCharmTrackLink", "GenCharmTrackLink"),
                                        ("GenCharmSeedLink", "nGenCharmSeedLink", "GenCharmSeedLink"),
                                        ("GenRecoLeptonMatch", "nGenRecoLeptonMatch", "GenRecoLeptonMatch")):
                if summary[field] != nrows(t[table]):
                    raise AssertionError(f"event {ev}: {field} disagrees with {table} rows")
            n_gen = summary["nGenParticles"]
            n_h, n_z = nrows(t["GenHiggs"]), nrows(t["GenZ"])
            n_l, n_c, n_ch = nrows(t["GenLepton"]), nrows(t["GenAssociatedCharm"]), nrows(t["GenCharmHadron"])
            n_gv = nrows(b["GVTable"])
            n_dau = nrows(b["GVDaughters"])
            refs(b["GVTable"]["genPartIdx"], n_gen, "GVTable.genPartIdx", False)
            refs(b["GVDaughters"]["genPartIdx"], n_gen, "GVDaughters.genPartIdx", False)
            refs(b["GVDaughters"]["hadronIndex"], n_gv, "GVDaughters.hadronIndex", False)
            n_track = len(b["GVDaughters"]["trkIdx"])
            n_seed = nrows(b["Seed"])
            n_graph_tracks = nrows(b["track"])
            for name, count in (("GenHiggs", n_h), ("GenZ", n_z), ("GenLepton", n_l),
                                ("GenAssociatedCharm", n_c), ("GenCharmHadron", n_ch)):
                refs(t[name]["genPartIdx"], n_gen, f"{name}.genPartIdx", False)
                refs(t[name]["firstCopyGenPartIdx"], n_gen, f"{name}.firstCopyGenPartIdx", False)
                refs(t[name]["lastCopyGenPartIdx"], n_gen, f"{name}.lastCopyGenPartIdx", False)
                if t[name]["genPartIdx"] != t[name]["lastCopyGenPartIdx"]:
                    raise AssertionError(f"event {ev}: {name}.genPartIdx is not its last-copy identity")
            refs(t["GenHiggs"]["motherGenPartIdx"], n_gen, "GenHiggs.motherGenPartIdx")
            refs(t["GenZ"]["higgsIdx"], n_h, "GenZ.higgsIdx")
            refs(t["GenZ"]["motherGenPartIdx"], n_gen, "GenZ.motherGenPartIdx")
            refs(t["GenLepton"]["zIdx"], n_z, "GenLepton.zIdx")
            refs(t["GenLepton"]["higgsIdx"], n_h, "GenLepton.higgsIdx")
            refs(t["GenLepton"]["tauAncestorGenPartIdx"], n_gen, "GenLepton.tauAncestorGenPartIdx")
            refs(t["GenLepton"]["motherGenPartIdx"], n_gen, "GenLepton.motherGenPartIdx")
            for i, zidx in enumerate(t["GenLepton"]["zIdx"]):
                if zidx >= 0 and t["GenLepton"]["higgsIdx"][i] != t["GenZ"]["higgsIdx"][zidx]:
                    raise AssertionError(f"event {ev}: GenLepton to GenZ Higgs ancestry mismatch")
            for name, prefix, valid in (("GenHiggs", "", t["GenHiggs"]["p4Valid"]),
                                        ("GenZ", "", t["GenZ"]["p4Valid"])):
                for i, ok in enumerate(valid):
                    p = [t[name][c][i] for c in ("px", "py", "pz", "energy")]
                    if ok and not all(math.isfinite(x) for x in p):
                        raise AssertionError(f"event {ev}: nonfinite {name} p4 row {i}")
                    if not ok and any(x != -9999 for x in p):
                        raise AssertionError(f"event {ev}: invalid {name} p4 missing sentinel row {i}")
            for row in t["GenLeptonZLink"]["genLeptonIdx"]:
                if row < 0 or row >= n_l:
                    raise AssertionError(f"event {ev}: GenLeptonZLink lepton reference invalid")
            refs(t["GenLeptonZLink"]["genZIdx"], n_z, "GenLeptonZLink.genZIdx", False)
            links = set(zip(t["GenLeptonZLink"]["genLeptonIdx"], t["GenLeptonZLink"]["genZIdx"]))
            for li, zi in enumerate(t["GenLepton"]["zIdx"]):
                if zi >= 0 and (li, zi) not in links:
                    raise AssertionError(f"event {ev}: GenLepton lacks reciprocal GenLeptonZLink")
            finite_p4(t["GenLepton"], "bare", t["GenLepton"]["p4Valid"])
            finite_p4(t["GenLepton"], "dressed", t["GenLepton"]["dressedP4Valid"])
            for i, cls in enumerate(t["GenZ"]["decayClass"]):
                if cls in (4, 5, 6) and not t["GenZ"]["directTauPair"][i]:
                    raise AssertionError(f"event {ev}: tau-mediated Z class without direct tau pair")
            refs(t["GenAssociatedCharm"]["higgsIdx"], n_h, "GenAssociatedCharm.higgsIdx")
            refs(t["GenAssociatedCharm"]["motherGenPartIdx"], n_gen, "GenAssociatedCharm.motherGenPartIdx")
            refs(t["GenAssociatedCharm"]["daughterGenPartIdx"], n_gen, "GenAssociatedCharm.daughterGenPartIdx")
            refs(t["GenAssociatedCharm"]["bottomAncestorGenPartIdx"], n_gen, "GenAssociatedCharm.bottomAncestorGenPartIdx")
            for i, valid_desc in enumerate(t["GenAssociatedCharm"]["descendantLinksValid"]):
                if not valid_desc and not t["GenAssociatedCharm"]["ancestryAmbiguous"][i]:
                    raise AssertionError(f"event {ev}: unresolved charm descendants are not marked ambiguous")
            refs(t["GenCharmHadron"]["bottomAncestorGenPartIdx"], n_gen, "GenCharmHadron.bottomAncestorGenPartIdx")
            refs(t["GenCharmHadron"]["gvIdx"], n_gv, "GenCharmHadron.gvIdx")
            for i, ngv in enumerate(t["GenCharmHadron"]["nGVMatches"]):
                gv_idx = t["GenCharmHadron"]["gvIdx"][i]
                if ngv == 0 and gv_idx != -1:
                    raise AssertionError(f"event {ev}: charm hadron without GV multiplicity has a GV index")
                if ngv == 1 and gv_idx < 0:
                    raise AssertionError(f"event {ev}: unique charm hadron GV mapping lacks its index")
                if ngv > 1 and (gv_idx != -1 or not t["GenCharmHadron"]["gvMatchAmbiguous"][i]):
                    raise AssertionError(f"event {ev}: multiple charm hadron GV mappings not marked ambiguous")
            for i, status in enumerate(t["GenCharmAncestry"]["associationStatus"]):
                if status not in (0, 1, 2, 3, 4):
                    raise AssertionError(f"event {ev}: unknown charm association status {status}")
                hi, gi = t["GenCharmAncestry"]["genCharmHadronIdx"][i], t["GenCharmAncestry"]["gvIdx"][i]
                if status == 0 and (hi < 0 or gi < 0):
                    raise AssertionError(f"event {ev}: association status 0 lacks hadron/GV")
                if status == 1 and (hi < 0 or gi != -1):
                    raise AssertionError(f"event {ev}: association status 1 inconsistent")
                if status == 2 and (hi != -1 or gi != -1):
                    raise AssertionError(f"event {ev}: association status 2 inconsistent")
                if status == 3 and (hi < 0 or gi < 0):
                    raise AssertionError(f"event {ev}: association status 3 lacks hadron/GV")
                if status == 4 and (hi < 0 or gi != -1 or summary["gvInputValid"]):
                    raise AssertionError(f"event {ev}: association status 4 inconsistent with missing GV input")
                if hi >= 0 and hi >= n_ch:
                    raise AssertionError(f"event {ev}: charm hadron reference out of range")
                if gi >= 0 and gi >= n_gv:
                    raise AssertionError(f"event {ev}: GV reference out of range")
            refs(t["GenCharmAncestry"]["genCharmIdx"], n_c, "GenCharmAncestry.genCharmIdx", False)
            refs(t["GenCharmRelations"]["genCharmIdx"], n_c, "GenCharmRelations.genCharmIdx", False)
            refs(t["GenCharmRelations"]["genPartIdx"], n_gen, "GenCharmRelations.genPartIdx", False)
            if any(kind not in (0, 1, 2, 3, 4) for kind in t["GenCharmRelations"]["relationType"]):
                raise AssertionError(f"event {ev}: unknown charm relation type")
            for row in range(n_c):
                member_rows = [g for c, g, typ in zip(t["GenCharmRelations"]["genCharmIdx"], t["GenCharmRelations"]["genPartIdx"], t["GenCharmRelations"]["relationType"]) if c == row and typ == 2]
                if not member_rows:
                    raise AssertionError(f"event {ev}: charm row {row} has no copy-chain relation rows")
                expected = {t["GenAssociatedCharm"]["firstCopyGenPartIdx"][row],
                            t["GenAssociatedCharm"]["lastCopyGenPartIdx"][row]}
                if not expected.issubset(set(member_rows)):
                    raise AssertionError(f"event {ev}: charm copy-chain relation omits a copy endpoint")
            for ai, hadron_idx in enumerate(t["GenCharmAncestry"]["genCharmHadronIdx"]):
                if hadron_idx < 0:
                    continue
                charm_idx = t["GenCharmAncestry"]["genCharmIdx"][ai]
                descendants = {g for c, g, kind in zip(t["GenCharmRelations"]["genCharmIdx"], t["GenCharmRelations"]["genPartIdx"], t["GenCharmRelations"]["relationType"]) if c == charm_idx and kind == 4}
                endpoints = {t["GenCharmHadron"]["firstCopyGenPartIdx"][hadron_idx], t["GenCharmHadron"]["lastCopyGenPartIdx"][hadron_idx]}
                if not endpoints.issubset(descendants):
                    raise AssertionError(f"event {ev}: charm-hadron ancestry row is not represented among charm descendants")
            for i, link in enumerate(t["GenCharmTrackLink"]["gvDaughterIdx"]):
                if link < 0 or link >= n_dau or link >= n_track:
                    raise AssertionError(f"event {ev}: GenCharmTrackLink daughter reference invalid")
                if t["GenCharmTrackLink"]["trackIdx"][i] < 0 or t["GenCharmTrackLink"]["trackIdx"][i] >= n_graph_tracks:
                    raise AssertionError(f"event {ev}: GenCharmTrackLink contains an invalid graph-track index")
                if t["GenCharmTrackLink"]["trackIdx"][i] != b["GVDaughters"]["trkIdx"][link]:
                    raise AssertionError(f"event {ev}: charm track link differs from existing GV match")
                if t["GenCharmTrackLink"]["gvIdx"][i] != b["GVDaughters"]["hadronIndex"][link]:
                    raise AssertionError(f"event {ev}: charm track link GV differs from daughter parent")
                if t["GenCharmTrackLink"]["genPartIdx"][i] != b["GVDaughters"]["genPartIdx"][link]:
                    raise AssertionError(f"event {ev}: charm track link generator identity differs from daughter")
            refs(t["GenCharmTrackLink"]["genCharmIdx"], n_c, "GenCharmTrackLink.genCharmIdx", False)
            refs(t["GenCharmTrackLink"]["genCharmHadronIdx"], n_ch, "GenCharmTrackLink.genCharmHadronIdx", False)
            refs(t["GenCharmTrackLink"]["gvIdx"], n_gv, "GenCharmTrackLink.gvIdx", False)
            refs(t["GenCharmSeedLink"]["genCharmIdx"], n_c, "GenCharmSeedLink.genCharmIdx", False)
            refs(t["GenCharmSeedLink"]["genCharmHadronIdx"], n_ch, "GenCharmSeedLink.genCharmHadronIdx", False)
            refs(t["GenCharmSeedLink"]["gvIdx"], n_gv, "GenCharmSeedLink.gvIdx", False)
            refs(t["GenCharmSeedLink"]["gvDaughterIdx"], n_dau, "GenCharmSeedLink.gvDaughterIdx", False)
            for i, seed in enumerate(t["GenCharmSeedLink"]["seedIdx"]):
                if seed < 0 or seed >= n_seed:
                    raise AssertionError(f"event {ev}: charm seed reference invalid")
                slot = t["GenCharmSeedLink"]["seedTrackSlot"][i]
                col = "trk1Idx" if slot == 0 else "trk2Idx" if slot == 1 else None
                if col is None or b["Seed"][col][seed] != t["GenCharmSeedLink"]["trackIdx"][i]:
                    raise AssertionError(f"event {ev}: charm seed track slot does not point to linked track")
            match = t["GenRecoLeptonMatch"]
            best_h = [i for i, flag in enumerate(b["CtxHiggs"]["isBest"]) if flag]
            if not summary["recoInputValid"] and (nrows(b["CtxHiggs"]) or nrows(b["CtxZ"]) or nrows(b["CtxLepton"]) or match["recoLeptonIdx"]):
                raise AssertionError(f"event {ev}: reconstructed association rows exist despite missing reco context")
            if len(best_h) > 1:
                raise AssertionError(f"event {ev}: multiple reconstructed best Higgs rows")
            if best_h:
                hi = best_h[0]
                expected_reco = []
                for zi in (b["CtxHiggs"]["z1Idx"][hi], b["CtxHiggs"]["z2Idx"][hi]):
                    if zi < 0 or zi >= nrows(b["CtxZ"]):
                        raise AssertionError(f"event {ev}: best Higgs has invalid Z reference")
                    expected_reco.extend((b["CtxZ"]["lepton1Idx"][zi], b["CtxZ"]["lepton2Idx"][zi]))
                if len(match["recoLeptonIdx"]) != 4 or set(match["recoLeptonIdx"]) != set(expected_reco):
                    raise AssertionError(f"event {ev}: reco/gen table does not cover exactly the best Higgs leptons")
            elif match["recoLeptonIdx"]:
                raise AssertionError(f"event {ev}: reco/gen matches exist without a best reconstructed Higgs")
            valid_gen = [g for g, ok in zip(match["genLeptonIdx"], match["matchValid"]) if ok]
            valid_reco = [r for r, ok in zip(match["recoLeptonIdx"], match["matchValid"]) if ok]
            if len(valid_gen) != len(set(valid_gen)) or len(valid_reco) != len(set(valid_reco)):
                raise AssertionError(f"event {ev}: reconstructed-to-generator lepton matching is not one-to-one")
            for i, ok in enumerate(match["matchValid"]):
                gi, ri = match["genLeptonIdx"][i], match["recoLeptonIdx"][i]
                if ok:
                    if gi < 0 or gi >= n_l or ri < 0 or ri >= nrows(b["CtxLepton"]):
                        raise AssertionError(f"event {ev}: valid reco-gen lepton match has invalid references")
                    if match["genPartIdx"][i] != t["GenLepton"]["genPartIdx"][gi] or match["genZIdx"][i] != t["GenLepton"]["zIdx"][gi]:
                        raise AssertionError(f"event {ev}: reco-gen match source references inconsistent")
                    if (t["GenLepton"]["pdgId"][gi] != b["CtxLepton"]["pdgId"][ri] or
                            t["GenLepton"]["charge"][gi] != b["CtxLepton"]["charge"][ri]):
                        raise AssertionError(f"event {ev}: valid reco-gen match has incompatible flavor/charge")
                    if not (match["deltaR"][i] >= 0 and match["deltaR"][i] < 0.1 and
                            match["relativePtDifference"][i] >= 0 and match["relativePtDifference"][i] < 0.5):
                        raise AssertionError(f"event {ev}: valid geometric match has invalid quality quantities")
                elif gi != -1 or match["genPartIdx"][i] != -1 or match["genZIdx"][i] != -1:
                    raise AssertionError(f"event {ev}: unmatched reco lepton lacks -1 references")
                elif match["deltaR"][i] != -9999 or match["relativePtDifference"][i] != -9999:
                    raise AssertionError(f"event {ev}: unmatched reco lepton lacks quality sentinels")
            mask = summary["inputMissingMask"]
            for bit, name in enumerate(("genInputValid", "recoInputValid", "gvInputValid", "gvDaughtersInputValid", "gvTrackMatchInputValid", "seedInputValid")):
                if bool(summary[name]) == bool(mask & (1 << bit)):
                    raise AssertionError(f"event {ev}: {name} disagrees with inputMissingMask bit {bit}")
            if not summary["genInputValid"]:
                if not (mask & 1) or n_gen or n_h or n_z or n_l or n_c or n_ch:
                    raise AssertionError(f"event {ev}: missing generator input behavior inconsistent")
            if not summary["gvInputValid"] and (mask & (1 << 2)) == 0:
                raise AssertionError(f"event {ev}: missing GV identity bit absent")
            if not summary["gvTrackMatchInputValid"] and nrows(t["GenCharmTrackLink"]):
                raise AssertionError(f"event {ev}: track links exist without GV track-match input")
            if not summary["seedInputValid"] and nrows(t["GenCharmSeedLink"]):
                raise AssertionError(f"event {ev}: seed links exist without Seed input")
            for name in totals:
                totals[name] += nrows(t[name])
        print(f"Validated {nevents} events")
        for name, count in totals.items():
            print(f"  {name}: {count} rows")


if __name__ == "__main__":
    main()
