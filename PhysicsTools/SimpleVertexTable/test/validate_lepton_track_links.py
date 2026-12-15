#!/usr/bin/env python3
"""Check Phase C lepton-to-track link integrity in NanoAOD output."""

import argparse
import math

import awkward as ak
import uproot


def read(tree, table, columns):
    out = {}
    for column in columns.split():
        name = f"{table}_{column}"
        if name not in tree.keys():
            raise AssertionError(f"Missing output branch: {name}")
        out[column] = ak.to_list(tree[name].array(library="ak"))
    return out


def read_singleton(tree, table, columns):
    """Read FlatTable singleton columns as one scalar value per event."""
    out = {}
    for column in columns.split():
        name = f"{table}_{column}"
        if name not in tree.keys():
            raise AssertionError(f"Missing output branch: {name}")
        values = ak.to_list(tree[name].array(library="ak"))
        scalars = []
        for event, value in enumerate(values):
            if isinstance(value, list):
                if len(value) != 1:
                    raise AssertionError(f"Expected singleton scalar in {name}, event {event}")
                value = value[0]
            scalars.append(value)
        out[column] = scalars
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("root_file")
    args = parser.parse_args()
    with uproot.open(args.root_file) as root:
        tree = root["Events"]
        links = read(tree, "CtxLeptonTrackLink", "ctxLeptonIdx sourceCollectionId sourceProcessIndex sourceProductIndex sourceIdx unpackedTrackIdx filteredTrackIdx nLeptonsOnFilteredTrack chargedPFIdx associationMethod candidateRole sourceReferenceValid exactMatchValid isAmbiguous trackMappingValid filteredMappingValid chargedPFMappingValid missingLinkStatus candidatePdgId candidateCharge candidatePt candidateEta candidatePhi deltaR relativePtDifference")
        leptons = read(tree, "CtxLepton", "sourceType sourceIdx sourceProcessIndex sourceProductIndex pdgId charge passFull fsrPhotonIdx")
        charged = read(tree, "CtxChargedPF", "sourceCollectionId sourceIdx unpackedTrackIdx filteredTrackIdx")
        pfsummary = read_singleton(tree, "CtxPFSummary", "nPackedInput nLostInput nUnpackedTracks nFilteredTracks")
        tracks = read(tree, "track", "pt")
        higgs = read(tree, "CtxHiggs", "isBest z1Idx z2Idx")
        zeds = read(tree, "CtxZ", "lepton1Idx lepton2Idx")

        for event in range(tree.num_entries):
            nleptons = len(leptons["sourceIdx"][event])
            ntracks = len(tracks["pt"][event])
            ncharged = len(charged["sourceIdx"][event])
            nunpacked = int(pfsummary["nUnpackedTracks"][event])
            source_sizes = {0: int(pfsummary["nPackedInput"][event]),
                            1: int(pfsummary["nLostInput"][event])}
            if int(pfsummary["nFilteredTracks"][event]) != ntracks:
                raise AssertionError(f"CtxPFSummary filtered count disagrees with track table in event {event}")
            rows = links["ctxLeptonIdx"][event]
            if nleptons and not rows:
                raise AssertionError(f"No association rows for {nleptons} leptons in event {event}")
            by_lepton = [[] for _ in range(nleptons)]
            for row, li in enumerate(rows):
                if not 0 <= li < nleptons:
                    raise AssertionError(f"Invalid CtxLepton row {li} in event {event}")
                by_lepton[li].append(row)
                collection = links["sourceCollectionId"][event][row]
                key = links["sourceIdx"][event][row]
                method = links["associationMethod"][event][row]
                role = links["candidateRole"][event][row]
                exact = bool(links["exactMatchValid"][event][row])
                status = links["missingLinkStatus"][event][row]
                unpacked = links["unpackedTrackIdx"][event][row]
                filtered = links["filteredTrackIdx"][event][row]
                cidx = links["chargedPFIdx"][event][row]
                if method not in range(4) or role not in range(4):
                    raise AssertionError(f"Unknown method/role in event {event}, row {row}")
                if ((method == 0 and role != 3) or (method == 2 and role != 0) or
                        (method == 3 and role != 1) or (method == 1 and role not in (0, 2))):
                    raise AssertionError(f"Association method and candidate role disagree in event {event}, row {row}")
                source_ref_valid = bool(links["sourceReferenceValid"][event][row])
                source_ref_expected = collection in source_sizes and 0 <= key < source_sizes[collection]
                if source_ref_valid != source_ref_expected:
                    raise AssertionError(f"Source-reference validity disagrees with input collection/key in event {event}, row {row}")
                exact_expected = role == 0 and collection in (0, 1) and source_ref_valid
                if exact != exact_expected:
                    raise AssertionError(f"Exact-match flag disagrees with source-reference validity in event {event}, row {row}")
                if exact and (key < 0):
                    raise AssertionError(f"Non-reference row marked exact in event {event}, row {row}")
                if exact:
                    if links["sourceProcessIndex"][event][row] < 0 or links["sourceProductIndex"][event][row] <= 0:
                        raise AssertionError(f"Exact ref has invalid ProductID components in event {event}, row {row}")
                    if (abs(links["candidatePdgId"][event][row]) != abs(leptons["pdgId"][event][li]) or
                            links["candidateCharge"][event][row] != leptons["charge"][event][li]):
                        raise AssertionError(f"Exact PF candidate identity disagrees with CtxLepton in event {event}, row {row}")
                if role == 1 and exact:
                    raise AssertionError(f"Electron footprint row marked exact in event {event}, row {row}")
                if role == 0 and collection in (0, 1) and source_ref_valid:
                    if links["candidatePdgId"][event][row] == 0 or links["candidateCharge"][event][row] == 0:
                        raise AssertionError(f"Lepton candidate lacks identity/charge in event {event}, row {row}")
                if unpacked >= 0:
                    if not links["trackMappingValid"][event][row] or unpacked >= nunpacked:
                        raise AssertionError(f"Bad unpacked track mapping in event {event}, row {row}")
                elif links["trackMappingValid"][event][row]:
                    raise AssertionError(f"Missing unpacked index marked valid in event {event}, row {row}")
                if filtered >= 0:
                    if unpacked < 0 or not links["filteredMappingValid"][event][row] or filtered >= ntracks:
                        raise AssertionError(f"Bad filtered graph mapping in event {event}, row {row}")
                    if status != 0:
                        raise AssertionError(f"Graph track has missing status {status} in event {event}, row {row}")
                elif unpacked >= 0:
                    mapping_valid = bool(links["filteredMappingValid"][event][row])
                    if status == 1:
                        if not mapping_valid:
                            raise AssertionError(f"Filtered-out track lacks a valid -1 map entry in event {event}, row {row}")
                    elif status in (4, 5):
                        if mapping_valid:
                            raise AssertionError(f"Unavailable/invalid filtered index marked valid in event {event}, row {row}")
                    else:
                        raise AssertionError(f"Unpacked track has inconsistent filtered status {status} in event {event}, row {row}")
                    if filtered != -1:
                        raise AssertionError(f"Missing filtered index is not -1 in event {event}, row {row}")
                if status == 1 and (unpacked < 0 or filtered != -1 or not links["filteredMappingValid"][event][row]):
                    raise AssertionError(f"Filtered-out status inconsistent in event {event}, row {row}")
                if status in (4, 5) and unpacked >= 0 and (filtered != -1 or links["filteredMappingValid"][event][row]):
                    raise AssertionError(f"Unavailable/invalid filtered status inconsistent in event {event}, row {row}")
                if cidx >= 0:
                    if cidx >= ncharged or not links["chargedPFMappingValid"][event][row]:
                        raise AssertionError(f"Bad CtxChargedPF index in event {event}, row {row}")
                    if (charged["sourceCollectionId"][event][cidx] != collection or
                            charged["sourceIdx"][event][cidx] != key):
                        raise AssertionError(f"CtxChargedPF source identity mismatch in event {event}, row {row}")
                    if role != 1 and (charged["unpackedTrackIdx"][event][cidx] != unpacked or
                                      charged["filteredTrackIdx"][event][cidx] != filtered):
                        raise AssertionError(f"CtxChargedPF track mappings disagree in event {event}, row {row}")
                elif links["chargedPFMappingValid"][event][row]:
                    raise AssertionError(f"Missing CtxChargedPF index marked valid in event {event}, row {row}")
                for col in ("deltaR", "relativePtDifference", "candidatePt", "candidateEta", "candidatePhi"):
                    value = links[col][event][row]
                    if not math.isfinite(value):
                        raise AssertionError(f"Nonfinite {col} in event {event}, row {row}")
                if links["relativePtDifference"][event][row] != -9999.0 and links["relativePtDifference"][event][row] < 0.0:
                    raise AssertionError(f"Negative relative pT diagnostic in event {event}, row {row}")

            for li, rows_for_lepton in enumerate(by_lepton):
                if not rows_for_lepton:
                    raise AssertionError(f"Lepton {li} has no link row in event {event}")
                primaries = [r for r in rows_for_lepton
                             if links["candidateRole"][event][r] == 0 and links["sourceReferenceValid"][event][r]]
                ambiguous = len(primaries) > 1
                for r in rows_for_lepton:
                    expected_ambiguous = ambiguous and r in primaries
                    if bool(links["isAmbiguous"][event][r]) != expected_ambiguous:
                        raise AssertionError(f"Ambiguity flags disagree for lepton {li} in event {event}")

            # Shared graph indices are diagnostic only: each source link and
            # candidate row remains in the table, and multiplicity counts
            # distinct CtxLepton rows rather than duplicate refs from one row.
            leptons_by_track = {}
            for row in range(len(rows)):
                if links["exactMatchValid"][event][row] and links["filteredTrackIdx"][event][row] >= 0:
                    leptons_by_track.setdefault(links["filteredTrackIdx"][event][row], set()).add(
                        links["ctxLeptonIdx"][event][row])
            for row in range(len(rows)):
                filtered = links["filteredTrackIdx"][event][row]
                expected_count = (len(leptons_by_track.get(filtered, set()))
                                  if links["exactMatchValid"][event][row] and filtered >= 0 else 0)
                if links["nLeptonsOnFilteredTrack"][event][row] != expected_count:
                    raise AssertionError(f"Filtered-track collision count mismatch in event {event}, row {row}")

            # Constituents are identified by following CtxHiggs -> CtxZ -> CtxLepton;
            # no duplicated selected/best-Higgs bit is stored in the link table.
            best = [i for i, flag in enumerate(higgs["isBest"][event]) if flag]
            if len(best) > 1:
                raise AssertionError(f"Multiple best Higgs rows in event {event}")
            for hi in best:
                for zi in (higgs["z1Idx"][event][hi], higgs["z2Idx"][event][hi]):
                    if zi < 0 or zi >= len(zeds["lepton1Idx"][event]):
                        raise AssertionError(f"Best Higgs has invalid Z row in event {event}")
                    for li in (zeds["lepton1Idx"][event][zi], zeds["lepton2Idx"][event][zi]):
                        if li < 0 or li >= nleptons or not leptons["passFull"][event][li]:
                            raise AssertionError(f"Best Higgs constituent is not selected in event {event}")
                        if not any(links["ctxLeptonIdx"][event][r] == li for r in rows):
                            raise AssertionError(f"Best Higgs constituent has no association rows in event {event}")

    print(f"Validated lepton-track links in {tree.num_entries} events")


if __name__ == "__main__":
    main()
