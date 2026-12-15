#!/usr/bin/env python3
"""Integrity checks for the Phase B reconstructed HZZ context tables."""

import argparse
import math

import awkward as ak
import numpy as np
import uproot


def branch(tree, name):
    if name not in tree.keys():
        raise AssertionError("Missing output branch: " + name)
    return tree[name].array(library="ak")


def check_p4_sum(rows, lhs_prefix, rhs_prefix, indices, event_index):
    for row, (a, b) in enumerate(indices):
        for component in ("Px", "Py", "Pz", "Energy"):
            lhs = rows[lhs_prefix + component][event_index][row]
            rhs = rows[rhs_prefix + component][event_index][a] + rows[rhs_prefix + component][event_index][b]
            if not np.isclose(lhs, rhs, atol=5e-3, rtol=5e-5):
                raise AssertionError(f"{lhs_prefix}{component} closure failed in event {event_index}, row {row}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("root_file")
    args = parser.parse_args()
    with uproot.open(args.root_file) as f:
        tree = f["Events"]
        required = {
            "CtxLepton_sourceType": branch(tree, "CtxLepton_sourceType"),
            "CtxLepton_sourceIdx": branch(tree, "CtxLepton_sourceIdx"),
            "CtxLepton_sourceProductId": branch(tree, "CtxLepton_sourceProductId"),
            "CtxLepton_fsrPhotonIdx": branch(tree, "CtxLepton_fsrPhotonIdx"),
            "CtxLepton_passFull": branch(tree, "CtxLepton_passFull"),
            "CtxLepton_mvaRaw": branch(tree, "CtxLepton_mvaRaw"),
            "CtxLepton_mvaScore": branch(tree, "CtxLepton_mvaScore"),
            "CtxLepton_mvaCategory": branch(tree, "CtxLepton_mvaCategory"),
            "CtxLepton_barePx": branch(tree, "CtxLepton_barePx"),
            "CtxLepton_barePy": branch(tree, "CtxLepton_barePy"),
            "CtxLepton_barePz": branch(tree, "CtxLepton_barePz"),
            "CtxLepton_bareEnergy": branch(tree, "CtxLepton_bareEnergy"),
            "CtxLepton_dressedPx": branch(tree, "CtxLepton_dressedPx"),
            "CtxLepton_dressedPy": branch(tree, "CtxLepton_dressedPy"),
            "CtxLepton_dressedPz": branch(tree, "CtxLepton_dressedPz"),
            "CtxLepton_dressedEnergy": branch(tree, "CtxLepton_dressedEnergy"),
            "CtxFSRPhoton_leptonIdx": branch(tree, "CtxFSRPhoton_leptonIdx"),
            "CtxFSRPhoton_packedCandidateIdx": branch(tree, "CtxFSRPhoton_packedCandidateIdx"),
            "CtxFSRPhoton_relIso03": branch(tree, "CtxFSRPhoton_relIso03"),
            "CtxFSRPhoton_dROverEt2": branch(tree, "CtxFSRPhoton_dROverEt2"),
            "CtxFSRPhoton_isSelected": branch(tree, "CtxFSRPhoton_isSelected"),
            "CtxFSRPhoton_p4Px": branch(tree, "CtxFSRPhoton_p4Px"),
            "CtxFSRPhoton_p4Py": branch(tree, "CtxFSRPhoton_p4Py"),
            "CtxFSRPhoton_p4Pz": branch(tree, "CtxFSRPhoton_p4Pz"),
            "CtxFSRPhoton_p4Energy": branch(tree, "CtxFSRPhoton_p4Energy"),
            "CtxZ_lepton1Idx": branch(tree, "CtxZ_lepton1Idx"),
            "CtxZ_lepton2Idx": branch(tree, "CtxZ_lepton2Idx"),
            "CtxZ_barePx": branch(tree, "CtxZ_barePx"),
            "CtxZ_barePy": branch(tree, "CtxZ_barePy"),
            "CtxZ_barePz": branch(tree, "CtxZ_barePz"),
            "CtxZ_bareEnergy": branch(tree, "CtxZ_bareEnergy"),
            "CtxZ_dressedPx": branch(tree, "CtxZ_dressedPx"),
            "CtxZ_dressedPy": branch(tree, "CtxZ_dressedPy"),
            "CtxZ_dressedPz": branch(tree, "CtxZ_dressedPz"),
            "CtxZ_dressedEnergy": branch(tree, "CtxZ_dressedEnergy"),
            "CtxHiggs_z1Idx": branch(tree, "CtxHiggs_z1Idx"),
            "CtxHiggs_z2Idx": branch(tree, "CtxHiggs_z2Idx"),
            "CtxHiggs_isSelected": branch(tree, "CtxHiggs_isSelected"),
            "CtxHiggs_isBest": branch(tree, "CtxHiggs_isBest"),
            "CtxHiggs_passM4l70": branch(tree, "CtxHiggs_passM4l70"),
            "CtxHiggs_inHiggsSignalWindow": branch(tree, "CtxHiggs_inHiggsSignalWindow"),
            "CtxHiggs_barePx": branch(tree, "CtxHiggs_barePx"),
            "CtxHiggs_barePy": branch(tree, "CtxHiggs_barePy"),
            "CtxHiggs_barePz": branch(tree, "CtxHiggs_barePz"),
            "CtxHiggs_bareEnergy": branch(tree, "CtxHiggs_bareEnergy"),
            "CtxHiggs_dressedPx": branch(tree, "CtxHiggs_dressedPx"),
            "CtxHiggs_dressedPy": branch(tree, "CtxHiggs_dressedPy"),
            "CtxHiggs_dressedPz": branch(tree, "CtxHiggs_dressedPz"),
            "CtxHiggs_dressedEnergy": branch(tree, "CtxHiggs_dressedEnergy"),
            "CtxHiggsSummary_nSourceElectrons": branch(tree, "CtxHiggsSummary_nSourceElectrons"),
            "CtxHiggsSummary_nSourceMuons": branch(tree, "CtxHiggsSummary_nSourceMuons"),
            "CtxHiggsSummary_nPackedPFCandidates": branch(tree, "CtxHiggsSummary_nPackedPFCandidates"),
            "CtxHiggsSummary_nHiggsCandidates": branch(tree, "CtxHiggsSummary_nHiggsCandidates"),
            "CtxHiggsSummary_bestHiggsIdx": branch(tree, "CtxHiggsSummary_bestHiggsIdx"),
        }
        rows = {k: ak.to_list(v) for k, v in required.items()}
        n_events = tree.num_entries
        if any(len(v) != n_events for v in rows.values()):
            raise AssertionError("Context table event counts do not match Events")

        for ievt in range(n_events):
            n_e = rows["CtxHiggsSummary_nSourceElectrons"][ievt]
            n_m = rows["CtxHiggsSummary_nSourceMuons"][ievt]
            n_pf = rows["CtxHiggsSummary_nPackedPFCandidates"][ievt]
            source_types = rows["CtxLepton_sourceType"][ievt]
            source_indices = rows["CtxLepton_sourceIdx"][ievt]
            product_ids = rows["CtxLepton_sourceProductId"][ievt]
            if not (len(source_types) == len(source_indices) == len(product_ids)):
                raise AssertionError(f"Lepton source identity columns differ in event {ievt}")
            for typ, idx, pid in zip(source_types, source_indices, product_ids):
                limit = n_m if typ == 0 else n_e
                if idx < 0 or idx >= limit or pid <= 0:
                    raise AssertionError(f"Invalid source lepton identity in event {ievt}")

            raw = rows["CtxLepton_mvaRaw"][ievt]
            score = rows["CtxLepton_mvaScore"][ievt]
            cats = rows["CtxLepton_mvaCategory"][ievt]
            for value, normalized, category in zip(raw, score, cats):
                if category >= 0 and not np.isclose(normalized, math.tanh(value), atol=2e-6):
                    raise AssertionError(f"Raw/normalized MVA mismatch in event {ievt}")

            lepton_fsr = rows["CtxLepton_fsrPhotonIdx"][ievt]
            fsr_n = len(rows["CtxFSRPhoton_leptonIdx"][ievt])
            for idx in lepton_fsr:
                if idx >= fsr_n:
                    raise AssertionError(f"Lepton FSR index out of range in event {ievt}")
            for packed_idx, iso, drEt2 in zip(
                rows["CtxFSRPhoton_packedCandidateIdx"][ievt],
                rows["CtxFSRPhoton_relIso03"][ievt],
                rows["CtxFSRPhoton_dROverEt2"][ievt],
            ):
                if packed_idx < 0 or packed_idx >= n_pf or iso > 1.8 or drEt2 >= 0.012:
                    raise AssertionError(f"FSR source or selection invalid in event {ievt}")
            for il, ifsr in enumerate(lepton_fsr):
                if ifsr < 0:
                    continue
                f = rows
                for component, pcomp in (("Px", "p4Px"), ("Py", "p4Py"), ("Pz", "p4Pz"), ("Energy", "p4Energy")):
                    lhs = f[f"CtxLepton_dressed{component}"][ievt][il]
                    rhs = f[f"CtxLepton_bare{component}"][ievt][il] + f[f"CtxFSRPhoton_{pcomp}"][ievt][ifsr]
                    if not np.isclose(lhs, rhs, atol=5e-3, rtol=5e-5):
                        raise AssertionError(f"Lepton dressing closure failed in event {ievt}")

            z_pairs = list(zip(rows["CtxZ_lepton1Idx"][ievt], rows["CtxZ_lepton2Idx"][ievt]))
            check_p4_sum(rows, "CtxZ_bare", "CtxLepton_bare", z_pairs, ievt)
            check_p4_sum(rows, "CtxZ_dressed", "CtxLepton_dressed", z_pairs, ievt)
            z_n = len(z_pairs)
            hz = list(zip(rows["CtxHiggs_z1Idx"][ievt], rows["CtxHiggs_z2Idx"][ievt]))
            for row, (z1, z2) in enumerate(hz):
                if min(z1, z2) < 0 or max(z1, z2) >= z_n:
                    raise AssertionError(f"Higgs Z index out of range in event {ievt}, row {row}")
            check_p4_sum(rows, "CtxHiggs_bare", "CtxZ_bare", hz, ievt)
            check_p4_sum(rows, "CtxHiggs_dressed", "CtxZ_dressed", hz, ievt)
            selected = rows["CtxHiggs_isSelected"][ievt]
            best = rows["CtxHiggs_isBest"][ievt]
            if sum(selected) != rows["CtxHiggsSummary_nHiggsCandidates"][ievt]:
                raise AssertionError(f"Higgs candidate count mismatch in event {ievt}")
            if sum(best) > 1 or any(b and not s for b, s in zip(best, selected)):
                raise AssertionError(f"Invalid best-candidate flags in event {ievt}")
            best_idx = rows["CtxHiggsSummary_bestHiggsIdx"][ievt]
            if (best_idx < 0) != (sum(best) == 0) or (best_idx >= 0 and not best[best_idx]):
                raise AssertionError(f"Summary best-candidate index mismatch in event {ievt}")

        print(f"Validated HZZ context integrity for {n_events} events in {args.root_file}")


if __name__ == "__main__":
    main()
