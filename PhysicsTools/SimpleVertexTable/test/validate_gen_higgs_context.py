#!/usr/bin/env python3
"""Independent integrity checks for Phase E generator Higgs/charm NanoAOD tables."""
import argparse
import math
from collections import defaultdict, deque

import awkward as ak
import uproot

MISSING = -9999.0
# Matching momenta and diagnostics are serialized as float columns. These
# bounds allow for float32 rounding when rebuilding geometry from NanoAOD.
MATCH_DR_SERIALIZATION_TOL = 2.0e-5
MATCH_RELPT_SERIALIZATION_TOL = 2.0e-5
MATCH_COST_SERIALIZATION_TOL = 5.0e-5


def cols(tree, table, names):
    result = {}
    for name in names.split() if isinstance(names, str) else names:
        branch = f"{table}_{name}"
        if branch not in tree.keys():
            raise AssertionError(f"Missing output branch: {branch}")
        result[name] = ak.to_list(tree[branch].array(library="ak"))
    return result


def optional_cols(tree, table, names, nevents):
    names = names.split() if isinstance(names, str) else names
    branches = [f"{table}_{name}" for name in names]
    present = [branch in tree.keys() for branch in branches]
    if not any(present):
        return {name: [[] for _ in range(nevents)] for name in names}
    if not all(present):
        raise AssertionError(f"Incomplete optional table {table}")
    return cols(tree, table, names)


def singleton_cols(tree, table, names):
    result = cols(tree, table, names)
    for name, events in result.items():
        normalized = []
        for iev, value in enumerate(events):
            if isinstance(value, list):
                if len(value) != 1:
                    raise AssertionError(f"Expected one event scalar for {table}_{name}, event {iev}")
                value = value[0]
            normalized.append(value)
        result[name] = normalized
    return result


def nrows(table):
    if not table:
        return 0
    value = next(iter(table.values()))
    # GenHiggsSummary is a NanoAOD singleton; singleton_cols normalizes its
    # branch values to event-level scalars instead of one-element lists.
    return len(value) if isinstance(value, list) else 1


def refs(values, upper, label, allow_missing=True):
    for i, value in enumerate(values):
        if allow_missing and value == -1:
            continue
        if value < 0 or value >= upper:
            raise AssertionError(f"{label}[{i}]={value} outside [0,{upper})")


def p4(table, prefix, i):
    return tuple(float(table[f"{prefix}{axis}"][i]) for axis in ("Px", "Py", "Pz", "Energy"))


def eta(v):
    momentum = math.sqrt(sum(x * x for x in v[:3]))
    if momentum == abs(v[2]):
        return math.copysign(math.inf, v[2])
    return 0.5 * math.log((momentum + v[2]) / (momentum - v[2]))


def delta_phi(a, b):
    return math.atan2(math.sin(a - b), math.cos(a - b))


def delta_r(a, b):
    return math.hypot(eta(a) - eta(b), delta_phi(math.atan2(a[1], a[0]), math.atan2(b[1], b[0])))


def add4(a, b):
    return tuple(x + y for x, y in zip(a, b))


def p4_close(a, b, where, atol=3.e-4, rtol=3.e-5):
    for x, y in zip(a, b):
        if not math.isfinite(x) or not math.isclose(x, y, rel_tol=rtol, abs_tol=atol):
            raise AssertionError(f"p4 mismatch at {where}: {a} vs {b}")


def check_p4(table, prefix, valid, where):
    for i, ok in enumerate(valid):
        values = p4(table, prefix, i)
        if ok:
            if not all(math.isfinite(x) for x in values):
                raise AssertionError(f"nonfinite valid p4 {where}[{i}]")
        elif any(x != MISSING for x in values):
            raise AssertionError(f"invalid p4 lacks {MISSING} sentinel at {where}[{i}]")


def solve_optimal(reco_rows, edges_by_reco, target_cardinality=None):
    """Return the minimum-cost assignment at maximum (or requested) cardinality."""
    best_card, best_cost, best = -1, float("inf"), None
    assignment = [-1] * len(reco_rows)
    used = set()

    def visit(pos, cardinality, cost):
        nonlocal best_card, best_cost, best
        if target_cardinality is not None and cardinality > target_cardinality:
            return
        if target_cardinality is not None and cardinality + len(reco_rows) - pos < target_cardinality:
            return
        if cardinality + len(reco_rows) - pos < best_card:
            return
        if pos == len(reco_rows):
            if target_cardinality is not None and cardinality != target_cardinality:
                return
            candidate = tuple(assignment)
            if cardinality > best_card or (cardinality == best_card and cost < best_cost) or (
                    cardinality == best_card and cost == best_cost and (best is None or candidate < best)):
                best_card, best_cost, best = cardinality, cost, candidate
            return
        assignment[pos] = -1
        visit(pos + 1, cardinality, cost)
        for gen_idx, dr, rel in edges_by_reco[pos]:
            if gen_idx in used:
                continue
            used.add(gen_idx)
            assignment[pos] = gen_idx
            visit(pos + 1, cardinality + 1, cost + dr + 1.e-6 * rel)
            used.remove(gen_idx)
        assignment[pos] = -1

    visit(0, 0, 0.)
    return best, best_card, best_cost


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root_file")
    ap.add_argument("--max-events", type=int, default=None)
    ap.add_argument("--max-delta-r", type=float, default=0.1)
    ap.add_argument("--max-relative-pt", type=float, default=0.5)
    args = ap.parse_args()
    with uproot.open(args.root_file) as root:
        tree = root["Events"]
        tables = {
            "GenHiggs": cols(tree, "GenHiggs", "genPartIdx firstCopyGenPartIdx lastCopyGenPartIdx motherGenPartIdx pdgId p4Valid px py pz energy mass ancestryValid copyChainAmbiguous"),
            "GenZ": cols(tree, "GenZ", "genPartIdx firstCopyGenPartIdx lastCopyGenPartIdx motherGenPartIdx higgsIdx nHiggsAncestors higgsAncestryValid higgsAncestryAmbiguous pdgId p4Valid px py pz energy mass decayClass directTauPair hasTauElectron hasTauMuon"),
            "GenLepton": cols(tree, "GenLepton", "genPartIdx firstCopyGenPartIdx lastCopyGenPartIdx motherGenPartIdx zIdx higgsIdx tauAncestorGenPartIdx pdgId charge status decayClass terminalStatus1 nominalMatchEligible isDirectZDaughter isDirectTauProduct p4Valid dressedP4Valid ancestryValid ancestryAmbiguous nDressedPhotons dressingAmbiguous barePx barePy barePz bareEnergy dressedPx dressedPy dressedPz dressedEnergy"),
            "GenLeptonZLink": cols(tree, "GenLeptonZLink", "genLeptonIdx genZIdx tauAncestorGenPartIdx ancestryAmbiguous"),
            "GenAssociatedCharm": cols(tree, "GenAssociatedCharm", "genPartIdx firstCopyGenPartIdx lastCopyGenPartIdx motherGenPartIdx daughterGenPartIdx pdgId status statusFlags p4Valid px py pz energy firstCopyP4Valid firstPx firstPy firstPz firstEnergy firstCopyStatus firstCopyStatusFlags lastCopyStatusFlags hardProcessGenPartIdx nHardProcessCopies hardProcessStatus hardProcessStatusFlags hardProcessRole hardProcessRoleValid hardProcessP4Valid hardPx hardPy hardPz hardEnergy ancestryValid descendantLinksValid unresolvedReference ancestryAmbiguous copyChainAmbiguous copyChainBranching copyChainCycle higgsIdx nHiggsAncestors bottomAncestorGenPartIdx nBottomAncestors commonHiggsProductionAncestorGenPartIdx hasCommonHiggsProductionAncestor isAssociatedProductionCandidate"),
            "GenAssociatedCharmHardCopies": cols(tree, "GenAssociatedCharmHardCopies", "genCharmIdx genPartIdx status statusFlags p4Valid px py pz energy"),
            "GenCharmHadron": cols(tree, "GenCharmHadron", "genPartIdx firstCopyGenPartIdx lastCopyGenPartIdx pdgId px py pz energy p4Valid ancestryValid descendantLinksValid ancestryAmbiguous copyChainAmbiguous copyChainBranching copyChainCycle unresolvedReference bottomAncestorGenPartIdx higgsAncestorGenPartIdx fromBottom nBottomAncestors nHiggsAncestors hasCharmQuarkAncestor nCharmAncestors multipleCharmAncestors gvIdx nGVMatches gvMatchAmbiguous"),
            "GenCharmHadronCopies": cols(tree, "GenCharmHadronCopies", "genCharmHadronIdx genPartIdx"),
            "GenCharmHadronGV": cols(tree, "GenCharmHadronGV", "genCharmHadronIdx gvIdx gvGenPartIdx"),
            "GenCharmAncestry": cols(tree, "GenCharmAncestry", "genCharmIdx genCharmHadronIdx gvIdx associationStatus fromBottom ancestryAmbiguous"),
            "GenCharmRelations": cols(tree, "GenCharmRelations", "genCharmIdx genPartIdx relationType relationIndex"),
            "GenCharmTrackLink": cols(tree, "GenCharmTrackLink", "genCharmIdx genCharmHadronIdx gvIdx gvDaughterIdx genPartIdx trackIdx trackHadronIdx"),
            "GenCharmSeedLink": cols(tree, "GenCharmSeedLink", "genCharmIdx genCharmHadronIdx gvIdx gvDaughterIdx trackIdx seedIdx seedTrackSlot"),
            "GenCharmSeedPair": cols(tree, "GenCharmSeedPair", "genCharmIdx genCharmHadronIdx gvIdx seedIdx track1Idx track2Idx"),
            "GenParticleMetadata": cols(tree, "GenParticleMetadata", "genPartIdx pdgId status statusFlags copyChainIdx nMothers nDaughters unresolvedMother unresolvedDaughter p4Valid px py pz energy productionVertexValid vx vy vz"),
            "GenParticleRelations": cols(tree, "GenParticleRelations", "srcGenPartIdx dstGenPartIdx relationType"),
            "GenCharmLHE": cols(tree, "GenCharmLHE", "lhePartIdx pdgId lheStatus role mother1LHEIdx mother2LHEIdx p4Valid px py pz energy"),
            "GenPhotonDressing": cols(tree, "GenPhotonDressing", "genPartIdx genZIdx genLeptonIdx nLeptonOptions nZOptions nHadronDecayAncestors nIncomingBeamAncestors ancestryValid ancestryAmbiguous isHadronDecayPhoton nominalAssigned deltaR"),
            "GenRecoLeptonMatch": cols(tree, "GenRecoLeptonMatch", "recoHiggsIdx recoLeptonIdx genLeptonIdx genPartIdx genZIdx matchValid matchAmbiguous tauMediated nGenOptions nRecoOptions deltaR relativePtDifference"),
            "GenHiggsSummary": singleton_cols(tree, "GenHiggsSummary", "inputMissingMask genInputValid recoInputValid gvInputValid gvDaughtersInputValid gvTrackMatchInputValid seedInputValid lheInputValid trackHadidxInputValid nGenParticles nLHEParticles nGenHiggs nGenZ nGenLepton nGenAssociatedCharm nGenAssociatedCharmHardCopies nGenCharmHadron nGenCharmAncestry nGenCharmTrackLink nGenCharmSeedLink nGenCharmHadronGV nGenCharmHadronCopies nGenCharmSeedPair nGenParticleMetadata nGenParticleRelations nGenCharmLHE nGenPhotonDressing nGenRecoLeptonMatch"),
        }
        base = {
            # NanoAOD table is named GV; GVTable is only the EDM instance label.
            "GV": optional_cols(tree, "GV", "genPartIdx", tree.num_entries),
            "GVDaughters": optional_cols(tree, "GVDaughters", "genPartIdx hadronIndex", tree.num_entries),
            "GVDaughtersMatch": optional_cols(tree, "GVDaughters", "trkIdx", tree.num_entries),
            "Seed": optional_cols(tree, "Seed", "trk1Idx trk2Idx", tree.num_entries),
            "track": optional_cols(tree, "track", "pt", tree.num_entries),
            "trackHadidx": optional_cols(tree, "track", "hadidx", tree.num_entries),
            "CtxHiggs": optional_cols(tree, "CtxHiggs", "isBest z1Idx z2Idx", tree.num_entries),
            "CtxZ": optional_cols(tree, "CtxZ", "lepton1Idx lepton2Idx", tree.num_entries),
            "CtxLepton": optional_cols(tree, "CtxLepton", "pdgId charge validP4 barePx barePy barePz bareEnergy", tree.num_entries),
        }
        nevents = tree.num_entries if args.max_events is None else min(tree.num_entries, args.max_events)
        totals = {name: 0 for name in tables}
        for ev in range(nevents):
            t = {name: {col: values[ev] for col, values in table.items()} for name, table in tables.items()}
            b = {name: {col: values[ev] for col, values in table.items()} for name, table in base.items()}
            s = t["GenHiggsSummary"]
            row_counts = {
                "GenHiggs": "nGenHiggs", "GenZ": "nGenZ", "GenLepton": "nGenLepton",
                "GenAssociatedCharm": "nGenAssociatedCharm", "GenAssociatedCharmHardCopies": "nGenAssociatedCharmHardCopies",
                "GenCharmHadron": "nGenCharmHadron", "GenCharmAncestry": "nGenCharmAncestry",
                "GenCharmTrackLink": "nGenCharmTrackLink", "GenCharmSeedLink": "nGenCharmSeedLink",
                "GenCharmHadronGV": "nGenCharmHadronGV", "GenCharmHadronCopies": "nGenCharmHadronCopies",
                "GenCharmSeedPair": "nGenCharmSeedPair", "GenParticleMetadata": "nGenParticleMetadata",
                "GenParticleRelations": "nGenParticleRelations", "GenCharmLHE": "nGenCharmLHE",
                "GenPhotonDressing": "nGenPhotonDressing", "GenRecoLeptonMatch": "nGenRecoLeptonMatch",
            }
            for table, field in row_counts.items():
                if s[field] != nrows(t[table]):
                    raise AssertionError(f"event {ev}: {field} disagrees with {table} row count")

            n_gen = s["nGenParticles"]
            n_h, n_z, n_l = nrows(t["GenHiggs"]), nrows(t["GenZ"]), nrows(t["GenLepton"])
            n_c, n_ch = nrows(t["GenAssociatedCharm"]), nrows(t["GenCharmHadron"])
            n_gv, n_dau = nrows(b["GV"]), nrows(b["GVDaughters"])
            n_track, n_seed = nrows(b["track"]), nrows(b["Seed"])
            if s["gvTrackMatchInputValid"] and nrows(b["GVDaughters"]) != nrows(b["GVDaughtersMatch"]):
                raise AssertionError(f"event {ev}: valid GVDaughters track extension is absent or misaligned")
            if s["trackHadidxInputValid"] and nrows(b["trackHadidx"]) != n_track:
                raise AssertionError(f"event {ev}: valid track.hadidx extension is not aligned with the track table")
            gv_source = b["GV"]["genPartIdx"]
            if len(gv_source) != len(set(gv_source)):
                raise AssertionError(f"event {ev}: GV rows do not have unique exact generator identities")
            gv_rows_by_gen = defaultdict(set)
            for gv_idx, gen_idx in enumerate(gv_source):
                if gen_idx < 0 or gen_idx >= n_gen:
                    raise AssertionError(f"event {ev}: GV.genPartIdx[{gv_idx}] out of merged-gen range")
                gv_rows_by_gen[gen_idx].add(gv_idx)
            refs(b["GVDaughters"]["genPartIdx"], n_gen, "GVDaughters.genPartIdx", False)
            refs(b["GVDaughters"]["hadronIndex"], n_gv, "GVDaughters.hadronIndex", False)
            refs(b["GVDaughtersMatch"]["trkIdx"], n_track, "GVDaughters.trkIdx")

            # All direct source and copy references are event-local merged collection indices.
            for name in ("GenHiggs", "GenZ", "GenLepton", "GenAssociatedCharm", "GenCharmHadron"):
                tab = t[name]
                refs(tab["genPartIdx"], n_gen, f"{name}.genPartIdx", False)
                refs(tab["firstCopyGenPartIdx"], n_gen, f"{name}.firstCopyGenPartIdx", False)
                refs(tab["lastCopyGenPartIdx"], n_gen, f"{name}.lastCopyGenPartIdx", False)
                if tab["genPartIdx"] != tab["lastCopyGenPartIdx"]:
                    raise AssertionError(f"event {ev}: {name}.genPartIdx is not its last-copy identity")
            refs(t["GenHiggs"]["motherGenPartIdx"], n_gen, "GenHiggs.motherGenPartIdx")
            refs(t["GenZ"]["motherGenPartIdx"], n_gen, "GenZ.motherGenPartIdx")
            refs(t["GenZ"]["higgsIdx"], n_h, "GenZ.higgsIdx")
            refs(t["GenLepton"]["motherGenPartIdx"], n_gen, "GenLepton.motherGenPartIdx")
            refs(t["GenLepton"]["tauAncestorGenPartIdx"], n_gen, "GenLepton.tauAncestorGenPartIdx")
            refs(t["GenLepton"]["zIdx"], n_z, "GenLepton.zIdx")
            refs(t["GenLepton"]["higgsIdx"], n_h, "GenLepton.higgsIdx")
            refs(t["GenLeptonZLink"]["genLeptonIdx"], n_l, "GenLeptonZLink.genLeptonIdx", False)
            refs(t["GenLeptonZLink"]["genZIdx"], n_z, "GenLeptonZLink.genZIdx", False)
            refs(t["GenLeptonZLink"]["tauAncestorGenPartIdx"], n_gen, "GenLeptonZLink.tauAncestorGenPartIdx")
            refs(t["GenAssociatedCharm"]["motherGenPartIdx"], n_gen, "GenAssociatedCharm.motherGenPartIdx")
            refs(t["GenAssociatedCharm"]["daughterGenPartIdx"], n_gen, "GenAssociatedCharm.daughterGenPartIdx")
            for column in ("hardProcessGenPartIdx", "bottomAncestorGenPartIdx", "commonHiggsProductionAncestorGenPartIdx"):
                refs(t["GenAssociatedCharm"][column], n_gen, f"GenAssociatedCharm.{column}")
            refs(t["GenAssociatedCharm"]["higgsIdx"], n_h, "GenAssociatedCharm.higgsIdx")
            for column in ("bottomAncestorGenPartIdx", "higgsAncestorGenPartIdx"):
                refs(t["GenCharmHadron"][column], n_gen, f"GenCharmHadron.{column}")
            refs(t["GenCharmHadron"]["gvIdx"], n_gv, "GenCharmHadron.gvIdx")
            refs(t["GenAssociatedCharmHardCopies"]["genCharmIdx"], n_c, "GenAssociatedCharmHardCopies.genCharmIdx", False)
            refs(t["GenAssociatedCharmHardCopies"]["genPartIdx"], n_gen, "GenAssociatedCharmHardCopies.genPartIdx", False)
            refs(t["GenCharmHadronCopies"]["genCharmHadronIdx"], n_ch, "GenCharmHadronCopies.genCharmHadronIdx", False)
            refs(t["GenCharmHadronCopies"]["genPartIdx"], n_gen, "GenCharmHadronCopies.genPartIdx", False)
            refs(t["GenCharmHadronGV"]["genCharmHadronIdx"], n_ch, "GenCharmHadronGV.genCharmHadronIdx", False)
            refs(t["GenCharmHadronGV"]["gvIdx"], n_gv, "GenCharmHadronGV.gvIdx", False)
            refs(t["GenCharmHadronGV"]["gvGenPartIdx"], n_gen, "GenCharmHadronGV.gvGenPartIdx", False)
            refs(t["GenCharmAncestry"]["genCharmIdx"], n_c, "GenCharmAncestry.genCharmIdx", False)
            refs(t["GenCharmAncestry"]["genCharmHadronIdx"], n_ch, "GenCharmAncestry.genCharmHadronIdx")
            refs(t["GenCharmAncestry"]["gvIdx"], n_gv, "GenCharmAncestry.gvIdx")
            refs(t["GenCharmRelations"]["genCharmIdx"], n_c, "GenCharmRelations.genCharmIdx", False)
            refs(t["GenCharmRelations"]["genPartIdx"], n_gen, "GenCharmRelations.genPartIdx", False)
            if any(x not in (0, 1, 2, 3, 4) for x in t["GenCharmRelations"]["relationType"]):
                raise AssertionError(f"event {ev}: invalid GenCharmRelations relationType")
            if t["GenCharmRelations"]["relationIndex"] != t["GenCharmRelations"]["genPartIdx"]:
                raise AssertionError(f"event {ev}: GenCharmRelations relationIndex is not a generator identity")
            for table in ("GenCharmTrackLink", "GenCharmSeedLink", "GenCharmSeedPair"):
                refs(t[table]["genCharmIdx"], n_c, f"{table}.genCharmIdx", False)
                refs(t[table]["genCharmHadronIdx"], n_ch, f"{table}.genCharmHadronIdx", False)
                refs(t[table]["gvIdx"], n_gv, f"{table}.gvIdx", False)
            refs(t["GenCharmTrackLink"]["gvDaughterIdx"], n_dau, "GenCharmTrackLink.gvDaughterIdx", False)
            refs(t["GenCharmTrackLink"]["genPartIdx"], n_gen, "GenCharmTrackLink.genPartIdx", False)
            refs(t["GenCharmTrackLink"]["trackIdx"], n_track, "GenCharmTrackLink.trackIdx", False)
            refs(t["GenCharmSeedLink"]["gvDaughterIdx"], n_dau, "GenCharmSeedLink.gvDaughterIdx", False)
            refs(t["GenCharmSeedLink"]["trackIdx"], n_track, "GenCharmSeedLink.trackIdx", False)
            refs(t["GenCharmSeedLink"]["seedIdx"], n_seed, "GenCharmSeedLink.seedIdx", False)
            if any(slot not in (0, 1) for slot in t["GenCharmSeedLink"]["seedTrackSlot"]):
                raise AssertionError(f"event {ev}: invalid GenCharmSeedLink endpoint slot")
            refs(t["GenCharmSeedPair"]["seedIdx"], n_seed, "GenCharmSeedPair.seedIdx", False)
            refs(t["GenCharmSeedPair"]["track1Idx"], n_track, "GenCharmSeedPair.track1Idx", False)
            refs(t["GenCharmSeedPair"]["track2Idx"], n_track, "GenCharmSeedPair.track2Idx", False)
            refs(t["GenPhotonDressing"]["genPartIdx"], n_gen, "GenPhotonDressing.genPartIdx", False)
            refs(t["GenPhotonDressing"]["genZIdx"], n_z, "GenPhotonDressing.genZIdx")
            refs(t["GenPhotonDressing"]["genLeptonIdx"], n_l, "GenPhotonDressing.genLeptonIdx")
            refs(t["GenRecoLeptonMatch"]["recoHiggsIdx"], nrows(b["CtxHiggs"]), "GenRecoLeptonMatch.recoHiggsIdx", False)
            refs(t["GenRecoLeptonMatch"]["recoLeptonIdx"], nrows(b["CtxLepton"]), "GenRecoLeptonMatch.recoLeptonIdx", False)
            refs(t["GenRecoLeptonMatch"]["genLeptonIdx"], n_l, "GenRecoLeptonMatch.genLeptonIdx")
            refs(t["GenRecoLeptonMatch"]["genPartIdx"], n_gen, "GenRecoLeptonMatch.genPartIdx")
            refs(t["GenRecoLeptonMatch"]["genZIdx"], n_z, "GenRecoLeptonMatch.genZIdx")

            # Generator metadata and exact edge rows are sufficient to interpret the stored indices offline.
            meta = t["GenParticleMetadata"]
            meta_by_gen = {}
            for i, gen_idx in enumerate(meta["genPartIdx"]):
                if gen_idx in meta_by_gen or gen_idx < 0 or gen_idx >= n_gen:
                    raise AssertionError(f"event {ev}: duplicate/invalid GenParticleMetadata identity {gen_idx}")
                meta_by_gen[gen_idx] = i
            relation_edges = set()
            mothers = defaultdict(set)
            daughters = defaultdict(set)
            for i, (src, dst, kind) in enumerate(zip(t["GenParticleRelations"]["srcGenPartIdx"],
                                                       t["GenParticleRelations"]["dstGenPartIdx"],
                                                       t["GenParticleRelations"]["relationType"])):
                if src not in meta_by_gen:
                    raise AssertionError(f"event {ev}: GenParticleRelations source absent from metadata")
                if kind in (0, 1):
                    if dst not in meta_by_gen:
                        raise AssertionError(f"event {ev}: GenParticleRelations target absent from metadata")
                    relation_edges.add((src, dst, kind))
                    (mothers[src] if kind == 0 else daughters[src]).add(dst)
                elif kind not in (2, 3) or dst != -1:
                    raise AssertionError(f"event {ev}: malformed unresolved particle relation")
            for src, dst, kind in relation_edges:
                reciprocal = (dst, src, 1 if kind == 0 else 0)
                if reciprocal not in relation_edges:
                    raise AssertionError(f"event {ev}: mother/daughter relation is not reciprocal")
            for gen_idx, mi in meta_by_gen.items():
                if len(mothers[gen_idx]) > meta["nMothers"][mi] or len(daughters[gen_idx]) > meta["nDaughters"][mi]:
                    raise AssertionError(f"event {ev}: saved relation count exceeds metadata count")
                unresolved_m = any(src == gen_idx and kind == 2 for src, _, kind in zip(
                    t["GenParticleRelations"]["srcGenPartIdx"], t["GenParticleRelations"]["dstGenPartIdx"], t["GenParticleRelations"]["relationType"]))
                unresolved_d = any(src == gen_idx and kind == 3 for src, _, kind in zip(
                    t["GenParticleRelations"]["srcGenPartIdx"], t["GenParticleRelations"]["dstGenPartIdx"], t["GenParticleRelations"]["relationType"]))
                if bool(meta["unresolvedMother"][mi]) != unresolved_m or bool(meta["unresolvedDaughter"][mi]) != unresolved_d:
                    raise AssertionError(f"event {ev}: unresolved metadata flags disagree with relation rows")
            def ancestor_nodes(start):
                result, queue = set(), deque([start])
                while queue:
                    node = queue.popleft()
                    for parent in mothers[node]:
                        if parent not in result:
                            result.add(parent); queue.append(parent)
                return result

            def ancestry_from_chain_members(members, stop_at_beam=False):
                """Walk mother edges; incoming status-4 beams terminate decay ancestry."""
                result, beam_chains, queue = set(), set(), deque()
                for member in members:
                    queue.extend(mothers[member])
                while queue:
                    node = queue.popleft()
                    if node in result:
                        continue
                    result.add(node)
                    mi = meta_by_gen.get(node)
                    if mi is None:
                        continue
                    if stop_at_beam and meta["status"][mi] == 4:
                        beam_chains.add(meta["copyChainIdx"][mi])
                        continue
                    queue.extend(mothers[node])
                return result, beam_chains

            higgs_row_by_chain = {meta["copyChainIdx"][meta_by_gen[g]]: i
                                  for i, g in enumerate(t["GenHiggs"]["firstCopyGenPartIdx"])}
            for zi, first in enumerate(t["GenZ"]["firstCopyGenPartIdx"]):
                chain_id = meta["copyChainIdx"][meta_by_gen[first]]
                z_members = {g for g, mi in meta_by_gen.items() if meta["copyChainIdx"][mi] == chain_id}
                z_ancestors = set()
                for member in z_members:
                    z_ancestors.update(ancestor_nodes(member))
                higgs_chains = {meta["copyChainIdx"][meta_by_gen[a]] for a in z_ancestors
                                if a in meta_by_gen and abs(meta["pdgId"][meta_by_gen[a]]) == 25}
                expected_higgs_idx = next(iter(higgs_chains)) if len(higgs_chains) == 1 else None
                expected_higgs_row = higgs_row_by_chain.get(expected_higgs_idx, -1) if expected_higgs_idx is not None else -1
                ancestry_valid = not any(meta["unresolvedMother"][meta_by_gen[a]] for a in z_members | z_ancestors)
                copy_branch, copy_cycle = copy_graph_flags(z_members, meta, meta_by_gen, mothers, daughters)
                ambiguity = copy_branch or copy_cycle or len(higgs_chains) > 1 or not ancestry_valid
                if (t["GenZ"]["nHiggsAncestors"][zi] != len(higgs_chains) or
                        t["GenZ"]["higgsIdx"][zi] != expected_higgs_row or
                        bool(t["GenZ"]["higgsAncestryValid"][zi]) != ancestry_valid or
                        bool(t["GenZ"]["higgsAncestryAmbiguous"][zi]) != ambiguity):
                    raise AssertionError(f"event {ev}: GenZ ancestry/ambiguity fields disagree with saved graph")

            # Lepton semantics and terminal status requirement for nominal matching.
            check_p4(t["GenLepton"], "bare", t["GenLepton"]["p4Valid"], "GenLepton bare")
            check_p4(t["GenLepton"], "dressed", t["GenLepton"]["dressedP4Valid"], "GenLepton dressed")
            for i, gen_idx in enumerate(t["GenLepton"]["genPartIdx"]):
                if t["GenLepton"]["p4Valid"][i]:
                    if gen_idx not in meta_by_gen:
                        raise AssertionError(f"event {ev}: valid GenLepton bare p4 has no metadata source")
                    p4_close(p4(t["GenLepton"], "bare", i),
                             tuple(meta[c][meta_by_gen[gen_idx]] for c in ("px", "py", "pz", "energy")),
                             f"event {ev} bare lepton source {i}")
            links = set(zip(t["GenLeptonZLink"]["genLeptonIdx"], t["GenLeptonZLink"]["genZIdx"]))
            if len(links) != len(t["GenLeptonZLink"]["genLeptonIdx"]):
                raise AssertionError(f"event {ev}: duplicate GenLeptonZLink rows")
            link_ambiguous = {(li, zi): bool(a) for li, zi, a in zip(
                t["GenLeptonZLink"]["genLeptonIdx"], t["GenLeptonZLink"]["genZIdx"],
                t["GenLeptonZLink"]["ancestryAmbiguous"])}
            tau_gen_by_chain = {}
            for gi, pdg in enumerate(t["GenLepton"]["pdgId"]):
                if abs(pdg) == 15:
                    gen_idx = t["GenLepton"]["lastCopyGenPartIdx"][gi]
                    tau_gen_by_chain[meta["copyChainIdx"][meta_by_gen[gen_idx]]] = gen_idx
            for i, (zidx, higgsidx, pdgid, category) in enumerate(zip(t["GenLepton"]["zIdx"], t["GenLepton"]["higgsIdx"],
                                                                       t["GenLepton"]["pdgId"], t["GenLepton"]["decayClass"])):
                if zidx >= 0:
                    if (i, zidx) not in links or t["GenZ"]["higgsIdx"][zidx] != higgsidx:
                        raise AssertionError(f"event {ev}: GenLepton Z/H references disagree with link table")
                terminal = abs(pdgid) in (11, 13) and t["GenLepton"]["status"][i] == 1
                if bool(t["GenLepton"]["terminalStatus1"][i]) != terminal:
                    raise AssertionError(f"event {ev}: terminal status-1 classification incorrect")
                first = t["GenLepton"]["firstCopyGenPartIdx"][i]
                direct_z = any(abs(meta["pdgId"][meta_by_gen[parent]]) == 23 for parent in mothers[first])
                lepton_chain = meta["copyChainIdx"][meta_by_gen[first]]
                same_chain = [idx for idx, mrow in meta_by_gen.items() if meta["copyChainIdx"][mrow] == lepton_chain]
                direct_tau_flag = any(meta["statusFlags"][meta_by_gen[idx]] & (1 << 4) for idx in same_chain)
                direct_tau_mother = any(abs(meta["pdgId"][meta_by_gen[parent]]) == 15 for parent in mothers[first])
                lepton_ancestors = set()
                for member in same_chain:
                    lepton_ancestors.update(ancestor_nodes(member))
                tau_ancestors = {meta["copyChainIdx"][meta_by_gen[a]] for a in lepton_ancestors
                                 if a in meta_by_gen and meta["copyChainIdx"][meta_by_gen[a]] != lepton_chain
                                 and abs(meta["pdgId"][meta_by_gen[a]]) == 15}
                direct_tau = (direct_tau_flag or direct_tau_mother) and len(tau_ancestors) == 1
                expected_tau = tau_gen_by_chain.get(next(iter(tau_ancestors))) if len(tau_ancestors) == 1 else None
                if t["GenLepton"]["tauAncestorGenPartIdx"][i] != (expected_tau if expected_tau is not None else -1):
                    raise AssertionError(f"event {ev}: tau ancestor reference disagrees with chain-level ancestry")
                z_options = {zi for li, zi in links if li == i}
                expected_z = next(iter(z_options)) if len(z_options) == 1 else -1
                expected_higgs = t["GenZ"]["higgsIdx"][expected_z] if expected_z >= 0 else -1
                if zidx != expected_z or higgsidx != expected_higgs:
                    raise AssertionError(f"event {ev}: GenLepton unique Z/H references disagree with ancestry links")
                for link_i, link_z, link_tau in zip(t["GenLeptonZLink"]["genLeptonIdx"],
                                                   t["GenLeptonZLink"]["genZIdx"],
                                                   t["GenLeptonZLink"]["tauAncestorGenPartIdx"]):
                    if link_i == i and link_tau != (expected_tau if expected_tau is not None else -1):
                        raise AssertionError(f"event {ev}: GenLeptonZLink tau reference mismatch")
                if bool(t["GenLepton"]["isDirectZDaughter"][i]) != direct_z:
                    raise AssertionError(f"event {ev}: direct-Z flag disagrees with saved mother graph")
                if bool(t["GenLepton"]["isDirectTauProduct"][i]) != direct_tau:
                    raise AssertionError(f"event {ev}: direct-tau-product flag disagrees with graph/status metadata")
                if not t["GenLepton"]["ancestryValid"][i] or len(z_options) != 1:
                    expected_class = 0
                elif abs(pdgid) == 15:
                    expected_class = 3 if direct_z else 8
                elif direct_z:
                    expected_class = 1 if abs(pdgid) == 11 else 2
                elif direct_tau:
                    expected_class = 4 if abs(pdgid) == 11 else 5
                else:
                    expected_class = 6 if abs(pdgid) == 11 else 7
                if category != expected_class:
                    raise AssertionError(f"event {ev}: lepton decay class disagrees with direct ancestry")
                resolved_ancestry = not any(meta["unresolvedMother"][meta_by_gen[x]] for x in set(same_chain) | lepton_ancestors)
                expected_ancestry_valid = resolved_ancestry
                if len(z_options) == 1:
                    only_z = next(iter(z_options))
                    expected_ancestry_valid &= (bool(t["GenZ"]["higgsAncestryValid"][only_z]) and
                                                 t["GenZ"]["nHiggsAncestors"][only_z] == 1 and
                                                 t["GenZ"]["higgsIdx"][only_z] >= 0)
                if bool(t["GenLepton"]["ancestryValid"][i]) != expected_ancestry_valid:
                    raise AssertionError(f"event {ev}: lepton ancestry validity disagrees with saved graph")
                copy_branch, copy_cycle = copy_graph_flags(set(same_chain), meta, meta_by_gen, mothers, daughters)
                z_ambiguous = len(z_options) != 1 or (len(z_options) == 1 and
                    bool(t["GenZ"]["higgsAncestryAmbiguous"][next(iter(z_options))]))
                expected_ancestry_ambiguous = (copy_branch or copy_cycle or z_ambiguous or len(tau_ancestors) > 1 or
                                                not expected_ancestry_valid)
                if bool(t["GenLepton"]["ancestryAmbiguous"][i]) != expected_ancestry_ambiguous:
                    raise AssertionError(f"event {ev}: lepton ancestry ambiguity disagrees with copy/Z/tau graph")
                for zi in z_options:
                    expected_link_ambiguous = (len(z_options) > 1 or len(tau_ancestors) > 1 or
                                               not expected_ancestry_valid or
                                               bool(t["GenZ"]["higgsAncestryAmbiguous"][zi]))
                    if link_ambiguous[(i, zi)] != expected_link_ambiguous:
                        raise AssertionError(f"event {ev}: GenLeptonZLink ambiguity flag is inconsistent")
                expected_eligible = terminal and bool(t["GenLepton"]["ancestryValid"][i]) and higgsidx >= 0 and category in (1, 2, 4, 5)
                if bool(t["GenLepton"]["nominalMatchEligible"][i]) != expected_eligible:
                    raise AssertionError(f"event {ev}: nominal matching eligibility inconsistent with terminal status/ancestry")
            for i, category in enumerate(t["GenZ"]["decayClass"]):
                if category in (4, 5, 6) and not t["GenZ"]["directTauPair"][i]:
                    raise AssertionError(f"event {ev}: tau-mediated GenZ class lacks a direct tau pair")

            # Photon alternatives, nominal hadron-photon veto, and dressed-p4 closure.
            photon_rows = t["GenPhotonDressing"]
            assigned = defaultdict(list)
            ambiguous_dressing = set()
            for i, gen_idx in enumerate(photon_rows["genPartIdx"]):
                if gen_idx not in meta_by_gen:
                    raise AssertionError(f"event {ev}: dressing photon missing from metadata")
                photon_meta = meta_by_gen[gen_idx]
                if abs(meta["pdgId"][photon_meta]) != 22 or meta["status"][photon_meta] != 1:
                    raise AssertionError(f"event {ev}: GenPhotonDressing source is not a stable photon")
                chain_id = meta["copyChainIdx"][photon_meta]
                photon_members = {g for g, mi in meta_by_gen.items() if meta["copyChainIdx"][mi] == chain_id}
                full_anc, _ = ancestry_from_chain_members(photon_members)
                decay_anc, beam_chains = ancestry_from_chain_members(photon_members, stop_at_beam=True)
                hadron_chains = {meta["copyChainIdx"][meta_by_gen[a]] for a in decay_anc
                                 if a in meta_by_gen and meta["status"][meta_by_gen[a]] != 4
                                 and is_hadron_id(meta["pdgId"][meta_by_gen[a]])}
                ancestry_valid = not any(meta["unresolvedMother"][meta_by_gen[a]]
                                         for a in photon_members | full_anc if a in meta_by_gen)
                z_options = set()
                for zi, zfirst in enumerate(t["GenZ"]["firstCopyGenPartIdx"]):
                    zchain = meta["copyChainIdx"][meta_by_gen[zfirst]]
                    if zchain in {meta["copyChainIdx"][meta_by_gen[a]] for a in full_anc if a in meta_by_gen} and \
                            t["GenZ"]["nHiggsAncestors"][zi] > 0 and t["GenZ"]["higgsAncestryValid"][zi]:
                        z_options.add(zi)
                if (photon_rows["nHadronDecayAncestors"][i] != len(hadron_chains) or
                        photon_rows["nIncomingBeamAncestors"][i] != len(beam_chains) or
                        bool(photon_rows["isHadronDecayPhoton"][i]) != bool(hadron_chains) or
                        bool(photon_rows["ancestryValid"][i]) != ancestry_valid or
                        photon_rows["nZOptions"][i] != len(z_options)):
                    raise AssertionError(f"event {ev}: decay-local photon ancestry diagnostics disagree with saved graph")
                expected_z = next(iter(z_options)) if len(z_options) == 1 else -1
                if photon_rows["genZIdx"][i] != expected_z:
                    raise AssertionError(f"event {ev}: photon unique GenZ reference disagrees with ancestry")
                copy_branch, copy_cycle = copy_graph_flags(photon_members, meta, meta_by_gen, mothers, daughters)
                same_pdg_indegree = {g: 0 for g in photon_members}
                same_pdg_outdegree = {g: 0 for g in photon_members}
                for src in photon_members:
                    for dst in daughters[src]:
                        if dst in photon_members and meta["pdgId"][meta_by_gen[src]] == meta["pdgId"][meta_by_gen[dst]]:
                            same_pdg_indegree[dst] += 1
                            same_pdg_outdegree[src] += 1
                copy_ambiguous = (copy_branch or copy_cycle or
                                  sum(value == 0 for value in same_pdg_indegree.values()) != 1 or
                                  sum(value == 0 for value in same_pdg_outdegree.values()) != 1)
                expected_ambiguous = (copy_ambiguous or not ancestry_valid or len(z_options) > 1 or
                    any(t["GenZ"]["higgsAncestryAmbiguous"][zi] for zi in z_options))
                if bool(photon_rows["ancestryAmbiguous"][i]) != expected_ambiguous:
                    raise AssertionError(f"event {ev}: photon ancestry ambiguity disagrees with copy/Z graph")

                options = []
                photon_p4 = tuple(meta[c][photon_meta] for c in ("px", "py", "pz", "energy"))
                for li in range(n_l):
                    if (t["GenLepton"]["nominalMatchEligible"][li] and t["GenLepton"]["zIdx"][li] in z_options):
                        dr = delta_r(p4(t["GenLepton"], "bare", li), photon_p4)
                        if math.isfinite(dr) and dr < args.max_delta_r:
                            options.append((dr, li))
                options.sort(key=lambda item: (item[0], item[1]))
                if photon_rows["nLeptonOptions"][i] != len(options):
                    raise AssertionError(f"event {ev}: photon eligible-lepton option count is incorrect")
                chosen = photon_rows["genLeptonIdx"][i]
                if options:
                    min_dr = options[0][0]
                    chosen_options = {li: dr for dr, li in options}
                    if chosen not in chosen_options or chosen_options[chosen] - min_dr > MATCH_DR_SERIALIZATION_TOL:
                        raise AssertionError(f"event {ev}: photon was not assigned to a nearest eligible lepton")
                    # If serialized distances are resolvably tied, production
                    # uses lowest GenLepton row as its deterministic tie break.
                    tied = [li for dr, li in options if math.isclose(dr, min_dr, rel_tol=0.0,
                                                                      abs_tol=MATCH_DR_SERIALIZATION_TOL)]
                    if len(tied) > 1 and all(chosen_options[li] == min_dr for li in tied) and chosen != min(tied):
                        raise AssertionError(f"event {ev}: exact serialized photon-distance tie is not deterministic")
                    expected_dr = chosen_options[chosen]
                else:
                    if chosen != -1:
                        raise AssertionError(f"event {ev}: photon has a lepton assignment without eligible options")
                    expected_dr = MISSING
                actual_dr = photon_rows["deltaR"][i]
                if expected_dr == MISSING:
                    if actual_dr != MISSING:
                        raise AssertionError(f"event {ev}: unassigned photon lacks missing DeltaR sentinel")
                elif not math.isclose(actual_dr, expected_dr, rel_tol=MATCH_DR_SERIALIZATION_TOL,
                                      abs_tol=MATCH_DR_SERIALIZATION_TOL):
                    raise AssertionError(f"event {ev}: nearest eligible photon DeltaR is incorrect")
                should_assign = chosen >= 0 and not hadron_chains and len(z_options) == 1
                if bool(photon_rows["nominalAssigned"][i]) != should_assign:
                    raise AssertionError(f"event {ev}: nominal photon assignment disagrees with dressing criteria")
                li = photon_rows["genLeptonIdx"][i]
                if photon_rows["nominalAssigned"][i]:
                    if li < 0 or li >= n_l or len(z_options) != 1:
                        raise AssertionError(f"event {ev}: nominal photon assignment has ambiguous references")
                    if t["GenLepton"]["zIdx"][li] != photon_rows["genZIdx"][i]:
                        raise AssertionError(f"event {ev}: dressed photon and lepton do not share the recorded Z")
                    assigned[li].append(gen_idx)
                    if photon_rows["nLeptonOptions"][i] > 1:
                        ambiguous_dressing.add(li)
                    dr = delta_r(p4(t["GenLepton"], "bare", li), photon_p4)
                    if not math.isclose(dr, photon_rows["deltaR"][i], rel_tol=2.e-5, abs_tol=2.e-5):
                        raise AssertionError(f"event {ev}: photon dressing DeltaR does not recompute")
            for li in range(n_l):
                if t["GenLepton"]["nDressedPhotons"][li] != len(assigned[li]):
                    raise AssertionError(f"event {ev}: dressed photon count disagrees with photon rows")
                if bool(t["GenLepton"]["dressingAmbiguous"][li]) != (li in ambiguous_dressing):
                    raise AssertionError(f"event {ev}: dressing ambiguity flag disagrees with assigned photon alternatives")
                expected = p4(t["GenLepton"], "bare", li)
                for photon_idx in assigned[li]:
                    row = meta_by_gen[photon_idx]
                    expected = add4(expected, tuple(meta[c][row] for c in ("px", "py", "pz", "energy")))
                if t["GenLepton"]["dressedP4Valid"][li]:
                    p4_close(p4(t["GenLepton"], "dressed", li), expected, f"event {ev} dressed lepton {li}")

            # Hard-process charm copies, individual p4s/flags, and copy-chain graph diagnostics.
            hard_rows_by_charm = defaultdict(list)
            for pi, valid in enumerate(t["GenAssociatedCharm"]["p4Valid"]):
                vals = tuple(t["GenAssociatedCharm"][c][pi] for c in ("px", "py", "pz", "energy"))
                if valid and not all(math.isfinite(v) for v in vals):
                    raise AssertionError(f"event {ev}: nonfinite valid GenAssociatedCharm p4")
                if not valid and any(v != MISSING for v in vals):
                    raise AssertionError(f"event {ev}: invalid GenAssociatedCharm p4 lacks sentinels")
            check_p4(t["GenAssociatedCharm"], "first", t["GenAssociatedCharm"]["firstCopyP4Valid"], "GenAssociatedCharm first-copy")
            check_p4(t["GenAssociatedCharm"], "hard", t["GenAssociatedCharm"]["hardProcessP4Valid"], "GenAssociatedCharm hard-copy")
            for i, ci in enumerate(t["GenAssociatedCharmHardCopies"]["genCharmIdx"]):
                hard_rows_by_charm[ci].append(i)
                gen_idx = t["GenAssociatedCharmHardCopies"]["genPartIdx"][i]
                if gen_idx not in meta_by_gen or not (t["GenAssociatedCharmHardCopies"]["statusFlags"][i] & (1 << 7)):
                    raise AssertionError(f"event {ev}: hard-copy row lacks matching metadata/status flag")
                p4_close(tuple(t["GenAssociatedCharmHardCopies"][c][i] for c in ("px", "py", "pz", "energy")),
                         tuple(meta[c][meta_by_gen[gen_idx]] for c in ("px", "py", "pz", "energy")),
                         f"event {ev} hard charm {gen_idx}")
            charm_members = defaultdict(set)
            charm_ancestors = defaultdict(set)
            charm_descendants = defaultdict(set)
            for ci, gen_idx, relation_type in zip(t["GenCharmRelations"]["genCharmIdx"], t["GenCharmRelations"]["genPartIdx"], t["GenCharmRelations"]["relationType"]):
                if relation_type == 2: charm_members[ci].add(gen_idx)
                elif relation_type == 3: charm_ancestors[ci].add(gen_idx)
                elif relation_type == 4: charm_descendants[ci].add(gen_idx)
            if len(charm_members) and len(t["GenCharmRelations"]["genPartIdx"]) != len(set(zip(
                    t["GenCharmRelations"]["genCharmIdx"], t["GenCharmRelations"]["genPartIdx"], t["GenCharmRelations"]["relationType"]))):
                raise AssertionError(f"event {ev}: duplicate charm relation rows")
            derived_descendants = {}
            for ci in range(n_c):
                charm = t["GenAssociatedCharm"]
                if charm["nHardProcessCopies"][ci] != len(hard_rows_by_charm[ci]):
                    raise AssertionError(f"event {ev}: hard copy multiplicity mismatch for charm row {ci}")
                hard_idx = charm["hardProcessGenPartIdx"][ci]
                if len(hard_rows_by_charm[ci]) == 1:
                    hr = hard_rows_by_charm[ci][0]
                    if hard_idx != t["GenAssociatedCharmHardCopies"]["genPartIdx"][hr]:
                        raise AssertionError(f"event {ev}: unique hard-copy reference mismatch")
                    if (charm["hardProcessStatus"][ci] != t["GenAssociatedCharmHardCopies"]["status"][hr] or
                            charm["hardProcessStatusFlags"][ci] != t["GenAssociatedCharmHardCopies"]["statusFlags"][hr]):
                        raise AssertionError(f"event {ev}: scalar hard-copy status/flags mismatch")
                    p4_close(tuple(charm[c][ci] for c in ("hardPx", "hardPy", "hardPz", "hardEnergy")),
                             tuple(t["GenAssociatedCharmHardCopies"][c][hr] for c in ("px", "py", "pz", "energy")),
                             f"event {ev} scalar hard charm {ci}")
                elif hard_idx != -1 or charm["hardProcessP4Valid"][ci]:
                    raise AssertionError(f"event {ev}: non-unique hard-copy provenance is not marked unresolved")
                if charm["hardProcessRole"][ci] != 0 or charm["hardProcessRoleValid"][ci]:
                    raise AssertionError(f"event {ev}: merged charm incoming/outgoing role was asserted without exact linkage")
                for field, ref in (("firstCopyGenPartIdx", "first"), ("genPartIdx", "last")):
                    idx = charm[field][ci]
                    if idx not in meta_by_gen:
                        raise AssertionError(f"event {ev}: charm {ref}-copy missing from metadata")
                    p4_close(tuple(charm[c][ci] for c in (("firstPx", "firstPy", "firstPz", "firstEnergy") if ref == "first" else ("px", "py", "pz", "energy"))),
                             tuple(meta[c][meta_by_gen[idx]] for c in ("px", "py", "pz", "energy")), f"event {ev} charm {ref} copy")
                first_idx = charm["firstCopyGenPartIdx"][ci]
                last_idx = charm["lastCopyGenPartIdx"][ci]
                if (charm["firstCopyStatus"][ci] != meta["status"][meta_by_gen[first_idx]] or
                        charm["firstCopyStatusFlags"][ci] != meta["statusFlags"][meta_by_gen[first_idx]]):
                    raise AssertionError(f"event {ev}: first-copy charm status/flags mismatch")
                if (charm["status"][ci] != meta["status"][meta_by_gen[last_idx]] or
                        charm["lastCopyStatusFlags"][ci] != meta["statusFlags"][meta_by_gen[last_idx]]):
                    raise AssertionError(f"event {ev}: last-copy charm status/flags mismatch")
                if not charm_members[ci] or not {charm["firstCopyGenPartIdx"][ci], charm["lastCopyGenPartIdx"][ci]}.issubset(charm_members[ci]):
                    raise AssertionError(f"event {ev}: charm copy membership table is incomplete")
                charm_relation_rows = [(g, r) for c, g, r in zip(t["GenCharmRelations"]["genCharmIdx"],
                                                                  t["GenCharmRelations"]["genPartIdx"],
                                                                  t["GenCharmRelations"]["relationType"]) if c == ci]
                expected_direct = {(g, 0) for g in mothers[charm["firstCopyGenPartIdx"][ci]]}
                expected_direct.update((g, 1) for g in daughters[charm["lastCopyGenPartIdx"][ci]])
                actual_direct = {(g, r) for g, r in charm_relation_rows if r in (0, 1)}
                if actual_direct != expected_direct:
                    raise AssertionError(f"event {ev}: charm direct mother/daughter relations disagree with saved graph")
                expected_members = {g for g, mrow in meta_by_gen.items()
                                    if meta["copyChainIdx"][mrow] == meta["copyChainIdx"][meta_by_gen[charm["firstCopyGenPartIdx"][ci]]]}
                if charm_members[ci] != expected_members:
                    raise AssertionError(f"event {ev}: charm copy membership rows are incomplete or duplicated")
                expected_branch, expected_cycle = copy_graph_flags(charm_members[ci], meta, meta_by_gen, mothers, daughters)
                if bool(charm["copyChainBranching"][ci]) != expected_branch or bool(charm["copyChainCycle"][ci]) != expected_cycle:
                    raise AssertionError(f"event {ev}: charm branching/cycle flags disagree with saved copy graph")
                if (expected_branch or expected_cycle) and not charm["copyChainAmbiguous"][ci]:
                    raise AssertionError(f"event {ev}: branching/cyclic charm copy chain not marked ambiguous")
                hard_members = {t["GenAssociatedCharmHardCopies"]["genPartIdx"][j] for j in hard_rows_by_charm[ci]}
                if not hard_members.issubset(charm_members[ci]):
                    raise AssertionError(f"event {ev}: hard-process charm copy is outside its copy component")
                derived = set()
                queue = deque(charm_members[ci])
                seen = set(charm_members[ci])
                while queue:
                    src = queue.popleft()
                    for dst in daughters[src]:
                        if dst not in seen:
                            seen.add(dst)
                            queue.append(dst)
                            if dst not in charm_members[ci]:
                                derived.add(dst)
                derived_descendants[ci] = derived
                if charm_descendants[ci] != derived:
                    raise AssertionError(f"event {ev}: GenCharmRelations descendants disagree with serialized mother/daughter graph")
                expected_ancestors = set()
                queue = deque(charm_members[ci])
                seen = set(charm_members[ci])
                while queue:
                    dst = queue.popleft()
                    for parent in mothers[dst]:
                        if parent not in seen:
                            seen.add(parent)
                            queue.append(parent)
                            if parent not in charm_members[ci]:
                                expected_ancestors.add(parent)
                if charm_ancestors[ci] != expected_ancestors:
                    raise AssertionError(f"event {ev}: GenCharmRelations ancestors disagree with serialized mother/daughter graph")
                ancestry_ok = not any(meta["unresolvedMother"][meta_by_gen[x]] for x in charm_members[ci] | expected_ancestors)
                descendants_ok = not any(meta["unresolvedDaughter"][meta_by_gen[x]] for x in charm_members[ci]) and not any(
                    meta["unresolvedMother"][meta_by_gen[x]] or meta["unresolvedDaughter"][meta_by_gen[x]] for x in derived)
                if bool(charm["ancestryValid"][ci]) != ancestry_ok or bool(charm["descendantLinksValid"][ci]) != descendants_ok:
                    raise AssertionError(f"event {ev}: charm reference-validity flags disagree with saved graph")
                if bool(charm["unresolvedReference"][ci]) != (not ancestry_ok or not descendants_ok):
                    raise AssertionError(f"event {ev}: charm unresolved-reference flag is inconsistent")
                expected_higgs = {meta["copyChainIdx"][meta_by_gen[x]] for x in expected_ancestors
                                  if abs(meta["pdgId"][meta_by_gen[x]]) == 25}
                expected_bottom = {meta["copyChainIdx"][meta_by_gen[x]] for x in expected_ancestors
                                   if has_bottom_flavor(meta["pdgId"][meta_by_gen[x]])}
                if len(expected_higgs) != charm["nHiggsAncestors"][ci] or len(expected_bottom) != charm["nBottomAncestors"][ci]:
                    raise AssertionError(f"event {ev}: charm Higgs/bottom ancestor multiplicities disagree with metadata graph")

            # Hadron copy chains are independent of whether a quark ancestor was found.
            hadron_members = defaultdict(set)
            for hi, gi in zip(t["GenCharmHadronCopies"]["genCharmHadronIdx"], t["GenCharmHadronCopies"]["genPartIdx"]):
                hadron_members[hi].add(gi)
            if len(t["GenCharmHadronCopies"]["genPartIdx"]) != len(set(zip(t["GenCharmHadronCopies"]["genCharmHadronIdx"],
                                                                            t["GenCharmHadronCopies"]["genPartIdx"]))):
                raise AssertionError(f"event {ev}: duplicate charm-hadron copy rows")
            hadron_gv = defaultdict(set)
            for hi, gv_idx, source_idx in zip(t["GenCharmHadronGV"]["genCharmHadronIdx"], t["GenCharmHadronGV"]["gvIdx"], t["GenCharmHadronGV"]["gvGenPartIdx"]):
                hadron_gv[hi].add(gv_idx)
                if source_idx != gv_source[gv_idx]:
                    raise AssertionError(f"event {ev}: charm-hadron GV source identity mismatch")
            if len(t["GenCharmHadronGV"]["gvIdx"]) != len(set(zip(t["GenCharmHadronGV"]["genCharmHadronIdx"],
                                                                       t["GenCharmHadronGV"]["gvIdx"]))):
                raise AssertionError(f"event {ev}: duplicate charm-hadron GV associations")
            for hi in range(n_ch):
                hadron = t["GenCharmHadron"]
                hadron_p4 = tuple(hadron[c][hi] for c in ("px", "py", "pz", "energy"))
                if hadron["p4Valid"][hi] and not all(math.isfinite(x) for x in hadron_p4):
                    raise AssertionError(f"event {ev}: nonfinite valid charm-hadron p4")
                if not hadron["p4Valid"][hi] and any(x != MISSING for x in hadron_p4):
                    raise AssertionError(f"event {ev}: invalid charm-hadron p4 lacks sentinels")
                if not hadron_members[hi] or not {hadron["firstCopyGenPartIdx"][hi], hadron["lastCopyGenPartIdx"][hi]}.issubset(hadron_members[hi]):
                    raise AssertionError(f"event {ev}: charm-hadron copy table is incomplete")
                expected_members = {g for g, mrow in meta_by_gen.items()
                                    if meta["copyChainIdx"][mrow] == meta["copyChainIdx"][meta_by_gen[hadron["firstCopyGenPartIdx"][hi]]]}
                if hadron_members[hi] != expected_members:
                    raise AssertionError(f"event {ev}: charm-hadron copy membership rows are incomplete")
                expected_branch, expected_cycle = copy_graph_flags(hadron_members[hi], meta, meta_by_gen, mothers, daughters)
                if bool(hadron["copyChainBranching"][hi]) != expected_branch or bool(hadron["copyChainCycle"][hi]) != expected_cycle:
                    raise AssertionError(f"event {ev}: charm-hadron branching/cycle flags disagree with saved graph")
                if (expected_branch or expected_cycle) and not hadron["copyChainAmbiguous"][hi]:
                    raise AssertionError(f"event {ev}: branching/cyclic hadron copy chain not marked ambiguous")
                anc, desc = set(), set()
                seen = set(hadron_members[hi]); queue = deque(hadron_members[hi])
                while queue:
                    node = queue.popleft()
                    for parent in mothers[node]:
                        if parent not in seen:
                            seen.add(parent); queue.append(parent)
                            if parent not in hadron_members[hi]: anc.add(parent)
                seen = set(hadron_members[hi]); queue = deque(hadron_members[hi])
                while queue:
                    node = queue.popleft()
                    for child in daughters[node]:
                        if child not in seen:
                            seen.add(child); queue.append(child)
                            if child not in hadron_members[hi]: desc.add(child)
                ancestry_ok = not any(meta["unresolvedMother"][meta_by_gen[x]] for x in hadron_members[hi] | anc)
                descendants_ok = not any(meta["unresolvedDaughter"][meta_by_gen[x]] for x in hadron_members[hi]) and not any(
                    meta["unresolvedMother"][meta_by_gen[x]] or meta["unresolvedDaughter"][meta_by_gen[x]] for x in desc)
                if bool(hadron["ancestryValid"][hi]) != ancestry_ok or bool(hadron["descendantLinksValid"][hi]) != descendants_ok:
                    raise AssertionError(f"event {ev}: charm-hadron reference-validity flags disagree with saved edges")
                if bool(hadron["unresolvedReference"][hi]) != (not ancestry_ok or not descendants_ok):
                    raise AssertionError(f"event {ev}: charm-hadron unresolved-reference flag is inconsistent")
                exact_gv = set().union(*(gv_rows_by_gen.get(g, set()) for g in hadron_members[hi]))
                if exact_gv != hadron_gv[hi] or len(exact_gv) != hadron["nGVMatches"][hi]:
                    raise AssertionError(f"event {ev}: exact charm-hadron to GV association is incomplete")
                scalar = hadron["gvIdx"][hi]
                if scalar != (next(iter(exact_gv)) if len(exact_gv) == 1 else -1):
                    raise AssertionError(f"event {ev}: scalar charm-hadron GV identity is inconsistent")
                expected_ancestors = {ci for ci in range(n_c) if derived_descendants[ci].intersection(hadron_members[hi])}
                if len(expected_ancestors) != hadron["nCharmAncestors"][hi] or bool(len(expected_ancestors) > 1) != bool(hadron["multipleCharmAncestors"][hi]):
                    raise AssertionError(f"event {ev}: charm-hadron ancestor multiplicity mismatch")
                if bool(hadron["hasCharmQuarkAncestor"][hi]) != bool(expected_ancestors):
                    raise AssertionError(f"event {ev}: charm-hadron ancestor-presence flag is inconsistent")

            # Reconstruct charm->hadron->GV association completeness from stored ancestry and exact identity tables.
            expected_ancestry = set()
            for ci in range(n_c):
                related = {hi for hi in range(n_ch) if charm_descendants[ci].intersection(hadron_members[hi])}
                if not related:
                    expected_ancestry.add((ci, -1, -1, 2))
                    continue
                for hi in related:
                    if not s["gvInputValid"]:
                        expected_ancestry.add((ci, hi, -1, 4))
                    elif not hadron_gv[hi]:
                        expected_ancestry.add((ci, hi, -1, 1))
                    else:
                        status = 3 if len(hadron_gv[hi]) > 1 else 0
                        for gv_idx in hadron_gv[hi]: expected_ancestry.add((ci, hi, gv_idx, status))
            actual_ancestry = set(zip(t["GenCharmAncestry"]["genCharmIdx"], t["GenCharmAncestry"]["genCharmHadronIdx"],
                                      t["GenCharmAncestry"]["gvIdx"], t["GenCharmAncestry"]["associationStatus"]))
            if expected_ancestry != actual_ancestry or len(actual_ancestry) != len(t["GenCharmAncestry"]["genCharmIdx"]):
                raise AssertionError(f"event {ev}: charm ancestry rows incomplete/inconsistent")

            # Existing GV daughter matching and track.hadidx convention are distinct and checked separately.
            expected_track_links = set()
            for ai, (ci, hi, gv_idx, status) in enumerate(zip(t["GenCharmAncestry"]["genCharmIdx"],
                                                               t["GenCharmAncestry"]["genCharmHadronIdx"],
                                                               t["GenCharmAncestry"]["gvIdx"],
                                                               t["GenCharmAncestry"]["associationStatus"])):
                if hi < 0 or gv_idx < 0 or not s["gvDaughtersInputValid"] or not s["gvTrackMatchInputValid"]:
                    continue
                for di, (daughter_gv, daughter_gen, track_idx) in enumerate(zip(b["GVDaughters"]["hadronIndex"], b["GVDaughters"]["genPartIdx"], b["GVDaughtersMatch"]["trkIdx"])):
                    if daughter_gv == gv_idx and track_idx >= 0:
                        expected_track_links.add((ci, hi, gv_idx, di, daughter_gen, track_idx))
            actual_track_links = set(zip(t["GenCharmTrackLink"]["genCharmIdx"], t["GenCharmTrackLink"]["genCharmHadronIdx"],
                                         t["GenCharmTrackLink"]["gvIdx"], t["GenCharmTrackLink"]["gvDaughterIdx"],
                                         t["GenCharmTrackLink"]["genPartIdx"], t["GenCharmTrackLink"]["trackIdx"]))
            if actual_track_links != expected_track_links or len(actual_track_links) != len(t["GenCharmTrackLink"]["genCharmIdx"]):
                raise AssertionError(f"event {ev}: GenCharmTrackLink differs from exact GV row ancestry plus existing GVDaughters_trkIdx")
            for i, track_idx in enumerate(t["GenCharmTrackLink"]["trackIdx"]):
                expected_hadidx = b["trackHadidx"]["hadidx"][track_idx] if s["trackHadidxInputValid"] and track_idx < nrows(b["trackHadidx"]) else -1
                if t["GenCharmTrackLink"]["trackHadronIdx"][i] != expected_hadidx:
                    raise AssertionError(f"event {ev}: track.hadidx truth convention was conflated with GVDaughters_trkIdx")
                hadidx = t["GenCharmTrackLink"]["trackHadronIdx"][i]
                if hadidx < -1 or hadidx >= n_gv:
                    raise AssertionError(f"event {ev}: track.hadidx does not reference a valid GV row or -1")

            expected_seed_links = set()
            for ci, hi, gv_idx, di, gen_idx, trk_idx in actual_track_links:
                for si, (t1, t2) in enumerate(zip(b["Seed"]["trk1Idx"], b["Seed"]["trk2Idx"])):
                    if t1 == trk_idx: expected_seed_links.add((ci, hi, gv_idx, di, trk_idx, si, 0))
                    if t2 == trk_idx: expected_seed_links.add((ci, hi, gv_idx, di, trk_idx, si, 1))
            actual_seed_links = set(zip(t["GenCharmSeedLink"]["genCharmIdx"], t["GenCharmSeedLink"]["genCharmHadronIdx"],
                                        t["GenCharmSeedLink"]["gvIdx"], t["GenCharmSeedLink"]["gvDaughterIdx"],
                                        t["GenCharmSeedLink"]["trackIdx"], t["GenCharmSeedLink"]["seedIdx"], t["GenCharmSeedLink"]["seedTrackSlot"]))
            if actual_seed_links != expected_seed_links or len(actual_seed_links) != len(t["GenCharmSeedLink"]["genCharmIdx"]):
                raise AssertionError(f"event {ev}: GenCharmSeedLink endpoint propagation is incomplete")
            expected_pairs = set()
            links_by_track = defaultdict(set)
            for ci, hi, gv_idx, di, gen_idx, trk_idx in actual_track_links:
                links_by_track[trk_idx].add((ci, hi, gv_idx))
            for si, (t1, t2) in enumerate(zip(b["Seed"]["trk1Idx"], b["Seed"]["trk2Idx"])):
                for key in links_by_track[t1].intersection(links_by_track[t2]):
                    expected_pairs.add((*key, si, t1, t2))
            actual_pairs = set(zip(t["GenCharmSeedPair"]["genCharmIdx"], t["GenCharmSeedPair"]["genCharmHadronIdx"],
                                   t["GenCharmSeedPair"]["gvIdx"], t["GenCharmSeedPair"]["seedIdx"],
                                   t["GenCharmSeedPair"]["track1Idx"], t["GenCharmSeedPair"]["track2Idx"]))
            if actual_pairs != expected_pairs or len(actual_pairs) != len(t["GenCharmSeedPair"]["genCharmIdx"]):
                raise AssertionError(f"event {ev}: both seed endpoints do not map to the same charm-linked GV consistently")

            # LHE is an independent, not exactly cross-linked, hard-process reference.
            if bool(s["lheInputValid"]) != bool(s["nLHEParticles"] >= 0):
                raise AssertionError(f"event {ev}: LHE availability/count inconsistent")
            for i, (status, role) in enumerate(zip(t["GenCharmLHE"]["lheStatus"], t["GenCharmLHE"]["role"])):
                expected_role = 1 if status == -1 else 2 if status in (1, 2) else 0
                if role != expected_role:
                    raise AssertionError(f"event {ev}: LHE incoming/outgoing role inconsistent with ISTUP")
                refs([t["GenCharmLHE"]["lhePartIdx"][i]], s["nLHEParticles"], "GenCharmLHE.lhePartIdx", False)
                refs([t["GenCharmLHE"]["mother1LHEIdx"][i], t["GenCharmLHE"]["mother2LHEIdx"][i]],
                     s["nLHEParticles"], "GenCharmLHE.motherLHEIdx")
            if not s["lheInputValid"] and nrows(t["GenCharmLHE"]):
                raise AssertionError(f"event {ev}: LHE charm rows exist without an LHE product")

            # Independently recompute one-to-one matching and its cardinality/cost from saved p4s.
            matches = t["GenRecoLeptonMatch"]
            best_rows = [i for i, flag in enumerate(b["CtxHiggs"]["isBest"]) if flag]
            if len(best_rows) > 1: raise AssertionError(f"event {ev}: more than one reconstructed best Higgs")
            reco_rows = []
            if best_rows:
                hi = best_rows[0]
                for zi in (b["CtxHiggs"]["z1Idx"][hi], b["CtxHiggs"]["z2Idx"][hi]):
                    if zi < 0 or zi >= nrows(b["CtxZ"]): raise AssertionError(f"event {ev}: best Higgs Z reference invalid")
                    reco_rows.extend((b["CtxZ"]["lepton1Idx"][zi], b["CtxZ"]["lepton2Idx"][zi]))
            if not s["recoInputValid"] or not reco_rows:
                if matches["recoLeptonIdx"]: raise AssertionError(f"event {ev}: reco-gen rows exist without valid best reco context")
            else:
                if (len(matches["recoLeptonIdx"]) != 4 or matches["recoLeptonIdx"] != reco_rows or
                        any(hidx != best_rows[0] for hidx in matches["recoHiggsIdx"])):
                    raise AssertionError(f"event {ev}: reco-gen rows do not preserve best-Higgs constituent order")
                edge_options, definite_options = [], []
                possible_gen_degree, definite_gen_degree = [0] * n_l, [0] * n_l
                for ri, reco_idx in enumerate(reco_rows):
                    options, definite = [], []
                    if reco_idx < 0 or reco_idx >= nrows(b["CtxLepton"]) or not b["CtxLepton"]["validP4"][reco_idx]:
                        edge_options.append(options); definite_options.append(definite); continue
                    rp4 = tuple(b["CtxLepton"][c][reco_idx] for c in ("barePx", "barePy", "barePz", "bareEnergy"))
                    rpt = math.hypot(rp4[0], rp4[1])
                    for gi in range(n_l):
                        if not t["GenLepton"]["nominalMatchEligible"][gi] or t["GenLepton"]["higgsIdx"][gi] < 0:
                            continue
                        if (t["GenLepton"]["pdgId"][gi] != b["CtxLepton"]["pdgId"][reco_idx] or
                                t["GenLepton"]["charge"][gi] != b["CtxLepton"]["charge"][reco_idx]): continue
                        gp4 = p4(t["GenLepton"], "bare", gi); gpt = math.hypot(gp4[0], gp4[1])
                        if rpt <= 0 or gpt <= 0: continue
                        dr = delta_r(rp4, gp4); rel = abs(rpt - gpt) / gpt
                        if not (math.isfinite(dr) and math.isfinite(rel)):
                            continue
                        if (dr < args.max_delta_r + MATCH_DR_SERIALIZATION_TOL and
                                rel < args.max_relative_pt + MATCH_RELPT_SERIALIZATION_TOL):
                            options.append((gi, dr, rel)); possible_gen_degree[gi] += 1
                        if (dr < args.max_delta_r - MATCH_DR_SERIALIZATION_TOL and
                                rel < args.max_relative_pt - MATCH_RELPT_SERIALIZATION_TOL):
                            definite.append((gi, dr, rel)); definite_gen_degree[gi] += 1
                    definite_options.append(definite)
                    edge_options.append(options)
                _, definite_max_card, _ = solve_optimal(reco_rows, definite_options)
                _, possible_max_card, _ = solve_optimal(reco_rows, edge_options)
                actual_card = sum(matches["matchValid"])
                if not definite_max_card <= actual_card <= possible_max_card:
                    raise AssertionError(f"event {ev}: reco-gen matching cardinality is inconsistent with serialized edge bounds")
                _, _, min_cost = solve_optimal(reco_rows, edge_options, target_cardinality=actual_card)
                actual_cost = sum(matches["deltaR"][i] + 1.e-6 * matches["relativePtDifference"][i]
                                  for i, ok in enumerate(matches["matchValid"]) if ok)
                if actual_cost > min_cost + MATCH_COST_SERIALIZATION_TOL:
                    raise AssertionError(f"event {ev}: reco-gen assignment cost exceeds serialization-aware minimum")
                assigned_gens = [gi for gi, ok in zip(matches["genLeptonIdx"], matches["matchValid"]) if ok]
                if len(assigned_gens) != len(set(assigned_gens)):
                    raise AssertionError(f"event {ev}: generator lepton assigned more than once")
                for i, ok in enumerate(matches["matchValid"]):
                    gi, ri = matches["genLeptonIdx"][i], matches["recoLeptonIdx"][i]
                    if not len(definite_options[i]) <= matches["nGenOptions"][i] <= len(edge_options[i]):
                        raise AssertionError(f"event {ev}: nGenOptions is outside serialization-aware candidate bounds")
                    if ok:
                        min_reco_options, max_reco_options = definite_gen_degree[gi], possible_gen_degree[gi]
                    else:
                        min_reco_options = max((definite_gen_degree[g] for g, _, _ in definite_options[i]), default=0)
                        max_reco_options = max((possible_gen_degree[g] for g, _, _ in edge_options[i]), default=0)
                    if not min_reco_options <= matches["nRecoOptions"][i] <= max_reco_options:
                        raise AssertionError(f"event {ev}: nRecoOptions is outside serialization-aware candidate bounds")
                    expected_ambiguous = matches["nGenOptions"][i] > 1 or matches["nRecoOptions"][i] > 1
                    if bool(matches["matchAmbiguous"][i]) != expected_ambiguous:
                        raise AssertionError(f"event {ev}: ambiguity flag disagrees with producer option-count definition")
                    if ok:
                        candidate = next((edge for edge in edge_options[i] if edge[0] == gi), None)
                        if candidate is None: raise AssertionError(f"event {ev}: matched generator not an admissible edge")
                        if not math.isclose(matches["deltaR"][i], candidate[1], rel_tol=1.e-4, abs_tol=MATCH_DR_SERIALIZATION_TOL):
                            raise AssertionError(f"event {ev}: stored reco-gen DeltaR does not recompute")
                        if not math.isclose(matches["relativePtDifference"][i], candidate[2], rel_tol=1.e-4, abs_tol=MATCH_RELPT_SERIALIZATION_TOL):
                            raise AssertionError(f"event {ev}: stored reco-gen relative pT does not recompute")
                        if matches["genPartIdx"][i] != t["GenLepton"]["genPartIdx"][gi] or matches["genZIdx"][i] != t["GenLepton"]["zIdx"][gi]:
                            raise AssertionError(f"event {ev}: reco-gen merged source references mismatch")
                        expected_tau = t["GenLepton"]["decayClass"][gi] in (4, 5)
                        if bool(matches["tauMediated"][i]) != expected_tau:
                            raise AssertionError(f"event {ev}: reco-gen tau-mediated flag mismatch")
                    elif gi != -1 or matches["genPartIdx"][i] != -1 or matches["genZIdx"][i] != -1 or matches["deltaR"][i] != MISSING or matches["relativePtDifference"][i] != MISSING or matches["tauMediated"][i]:
                        raise AssertionError(f"event {ev}: unmatched reco row has non-sentinel match fields")

            # Missing-input masks and empty-input behavior are checked against the saved contents.
            valid_fields = ("genInputValid", "recoInputValid", "gvInputValid", "gvDaughtersInputValid",
                            "gvTrackMatchInputValid", "seedInputValid", "lheInputValid", "trackHadidxInputValid")
            for bit, name in enumerate(valid_fields):
                if bool(s[name]) == bool(s["inputMissingMask"] & (1 << bit)):
                    raise AssertionError(f"event {ev}: {name} disagrees with inputMissingMask bit {bit}")
            if not s["genInputValid"]:
                gen_dependent = ("GenHiggs", "GenZ", "GenLepton", "GenLeptonZLink", "GenAssociatedCharm",
                                 "GenAssociatedCharmHardCopies", "GenCharmHadron", "GenCharmHadronCopies",
                                 "GenCharmHadronGV", "GenCharmAncestry", "GenCharmRelations", "GenCharmTrackLink",
                                 "GenCharmSeedLink", "GenCharmSeedPair", "GenParticleMetadata",
                                 "GenParticleRelations", "GenPhotonDressing", "GenRecoLeptonMatch")
                if n_gen or any(nrows(t[name]) for name in gen_dependent):
                    raise AssertionError(f"event {ev}: missing merged-gen input did not produce empty generator tables")
            if not s["gvInputValid"] and nrows(t["GenCharmHadronGV"]):
                raise AssertionError(f"event {ev}: exact hadron-GV rows exist without GV source identities")
            if (not s["gvDaughtersInputValid"] or not s["gvTrackMatchInputValid"]) and nrows(t["GenCharmTrackLink"]):
                raise AssertionError(f"event {ev}: charm track links exist without the required existing match inputs")
            if not s["seedInputValid"] and (nrows(t["GenCharmSeedLink"]) or nrows(t["GenCharmSeedPair"])):
                raise AssertionError(f"event {ev}: seed associations exist without Seed input")
            if not s["trackHadidxInputValid"] and any(x != -1 for x in t["GenCharmTrackLink"]["trackHadronIdx"]):
                raise AssertionError(f"event {ev}: missing existing track.hadidx input did not retain missing sentinel")
            if not s["recoInputValid"] and nrows(t["GenRecoLeptonMatch"]):
                raise AssertionError(f"event {ev}: reco-gen matches exist without reconstructed tables")
            for name in totals:
                totals[name] += nrows(t[name])
        print(f"Validated {nevents} events")
        for name, count in totals.items():
            print(f"  {name}: {count} rows")


def is_hadron_id(pdgid):
    return 100 <= abs(pdgid) < 1_000_000_000


def has_bottom_flavor(pdgid):
    value = abs(pdgid)
    if value == 5:
        return True
    if value < 100 or value >= 1_000_000_000:
        return False
    return (value // 10) % 10 == 5 or (value // 100) % 10 == 5 or (value // 1000) % 10 == 5


def copy_graph_flags(members, meta, meta_by_gen, mothers, daughters):
    indegree = {idx: 0 for idx in members}
    outdegree = {idx: 0 for idx in members}
    for src in members:
        for dst in daughters[src]:
            if dst in members and meta["pdgId"][meta_by_gen[src]] == meta["pdgId"][meta_by_gen[dst]]:
                indegree[dst] += 1; outdegree[src] += 1
    branching = any(v > 1 for v in indegree.values()) or any(v > 1 for v in outdegree.values())
    queue = deque(i for i in members if indegree[i] == 0)
    visited = 0
    while queue:
        src = queue.popleft(); visited += 1
        for dst in daughters[src]:
            if dst in members and meta["pdgId"][meta_by_gen[src]] == meta["pdgId"][meta_by_gen[dst]]:
                indegree[dst] -= 1
                if indegree[dst] == 0: queue.append(dst)
    return branching, visited != len(members)


if __name__ == "__main__":
    main()
