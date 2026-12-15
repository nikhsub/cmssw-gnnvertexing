#!/usr/bin/env python3
"""Recompute Phase B HZZ selection and table integrity from NanoAOD output."""

import argparse
import math

import awkward as ak
import numpy as np
import uproot

MISSING = -9999.0
Z_MASS = 91.1876
MVA_CUTS = (1.49603193295, 1.52414154008, 1.77694249574,
            0.199463934736, 0.076063564084, -0.572118857519)


def p4(rows, prefix, event, row):
    return tuple(float(rows[f"{prefix}{c}"][event][row])
                 for c in ("Px", "Py", "Pz", "Energy"))


def mass(v):
    m2 = v[3] * v[3] - sum(x * x for x in v[:3])
    return math.sqrt(max(0.0, m2))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def pt(v):
    return math.hypot(v[0], v[1])


def eta(v):
    p = math.sqrt(sum(x * x for x in v[:3]))
    if p == abs(v[2]):
        return math.copysign(math.inf, v[2])
    return 0.5 * math.log((p + v[2]) / (p - v[2]))


def phi(v):
    return math.atan2(v[1], v[0])


def delta_phi(a, b):
    return math.atan2(math.sin(a - b), math.cos(a - b))


def delta_r(a, b):
    return math.hypot(eta(a) - eta(b), delta_phi(phi(a), phi(b)))


def close(a, b, where):
    if not np.isclose(a, b, atol=5e-3, rtol=5e-5):
        raise AssertionError(f"Four-vector closure failed at {where}: {a} vs {b}")


def require(tree, names):
    out = {}
    for name in names:
        if name not in tree.keys():
            raise AssertionError("Missing output branch: " + name)
        out[name] = ak.to_list(tree[name].array(library="ak"))
    return out


def choose_best(rows, ievt, selected, z1s, z2s):
    winner = -1
    for i in selected:
        if winner < 0:
            winner = i
            continue
        mi = mass(p4(rows, "CtxZ_dressed", ievt, z1s[i]))
        mw = mass(p4(rows, "CtxZ_dressed", ievt, z1s[winner]))
        if z1s[i] == z1s[winner]:
            zi = z2s[i]
            zw = z2s[winner]
            pti = sum(pt(p4(rows, "CtxLepton_bare", ievt, li)) for li in
                      (rows["CtxZ_lepton1Idx"][ievt][zi], rows["CtxZ_lepton2Idx"][ievt][zi]))
            ptw = sum(pt(p4(rows, "CtxLepton_bare", ievt, li)) for li in
                      (rows["CtxZ_lepton1Idx"][ievt][zw], rows["CtxZ_lepton2Idx"][ievt][zw]))
            if pti > ptw:
                winner = i
            elif pti == ptw and candidate_key(rows, ievt, i, z1s, z2s) < candidate_key(rows, ievt, winner, z1s, z2s):
                winner = i
        elif abs(mi - Z_MASS) < abs(mw - Z_MASS):
            winner = i
        elif abs(mi - Z_MASS) == abs(mw - Z_MASS) and candidate_key(rows, ievt, i, z1s, z2s) < candidate_key(rows, ievt, winner, z1s, z2s):
            winner = i
    return winner


def candidate_key(rows, ievt, hi, z1s, z2s):
    key = []
    for zi in (z1s[hi], z2s[hi]):
        for li in (rows["CtxZ_lepton1Idx"][ievt][zi], rows["CtxZ_lepton2Idx"][ievt][zi]):
            key.append((rows["CtxLepton_sourceType"][ievt][li], rows["CtxLepton_sourceIdx"][ievt][li]))
    return tuple(sorted(key))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root_file")
    args = ap.parse_args()
    names = []
    def add_names(table, columns):
        names.extend(f"{table}_{x}" for x in columns)
    add_names("CtxLepton", "sourceType sourceIdx sourceProductId sourceProcessIndex sourceProductIndex pdgId charge passKinematic passImpact passId passIsolation passFull passFSRAssociation validP4 validDxy validDz validSIP3D validIsolation validMVA momentumCorrectionValid momentumCorrectionFactor isPFMuon isGlobalMuon isTrackerMuon matchedStations highPtId rawPt rawEta mvaEtaSC dxy dz sip3d iso03 iso03FsrCorr isoCharged isoNeutral isoPhoton isoPU mvaCategory mvaRaw mvaScore fsrPhotonIdx".split())
    for p in ("bare", "dressed"):
        add_names("CtxLepton", [p + c for c in ("Px", "Py", "Pz", "Energy", "Mass")])
    add_names("CtxFSRPhoton", "packedCandidateIdx leptonIdx leptonType isSelected relIso03 dR dROverEt2".split())
    add_names("CtxFSRPhoton", ["p4" + c for c in ("Px", "Py", "Pz", "Energy", "Mass")])
    add_names("CtxZ", "lepton1Idx lepton2Idx".split())
    for p in ("bare", "dressed"):
        add_names("CtxZ", [p + c for c in ("Px", "Py", "Pz", "Energy", "Mass")])
    add_names("CtxHiggs", "z1Idx z2Idx passLeptonPt passMinDeltaR passOppositeChargeMass passSmartCut isSelected passM4l70 inHiggsSignalWindow isBest mass massBare".split())
    for p in ("bare", "dressed"):
        add_names("CtxHiggs", [p + c for c in ("Px", "Py", "Pz", "Energy", "Mass")])
    add_names("CtxHiggsSummary", "electronInputsValid electronCalibrationRowsValid electronMvaInputsValid muonInputsValid fsrInputsValid primaryVertexValid nLeptonInput nLeptonSelected nFSRPhoton nSourceElectrons nSourceMuons nPackedPFCandidates nZ nHiggsCandidates nHiggsPairings bestHiggsIdx signalMassMin signalMassMax".split())

    with uproot.open(args.root_file) as f:
        tree = f["Events"]
        r = require(tree, names)
        for ev in range(tree.num_entries):
            nmu, nele = r["CtxHiggsSummary_nSourceMuons"][ev], r["CtxHiggsSummary_nSourceElectrons"][ev]
            summary = lambda col: r[f"CtxHiggsSummary_{col}"][ev]
            if bool(summary("electronInputsValid")) != (bool(summary("electronCalibrationRowsValid")) and bool(summary("electronMvaInputsValid"))):
                raise AssertionError(f"Electron input validity flags disagree in event {ev}")
            if not summary("muonInputsValid") and nmu != 0:
                raise AssertionError(f"Missing muon input reported nonzero size in event {ev}")
            if not summary("fsrInputsValid") and summary("nFSRPhoton") != 0:
                raise AssertionError(f"Missing FSR input produced photons in event {ev}")
            if not summary("primaryVertexValid") and summary("nFSRPhoton") != 0:
                raise AssertionError(f"FSR reconstruction ran without a valid PV in event {ev}")
            nleps = len(r["CtxLepton_sourceIdx"][ev])
            if nleps != r["CtxHiggsSummary_nLeptonInput"][ev]:
                raise AssertionError(f"Lepton input count mismatch in event {ev}")
            for i in range(nleps):
                typ = r["CtxLepton_sourceType"][ev][i]
                idx = r["CtxLepton_sourceIdx"][ev][i]
                limit = nmu if typ == 0 else nele
                if typ not in (0, 1) or not 0 <= idx < limit or r["CtxLepton_sourceProductId"][ev][i] <= 0:
                    raise AssertionError(f"Bad source identity in event {ev}, lepton {i}")
                if r["CtxLepton_sourceProductIndex"][ev][i] <= 0 or r["CtxLepton_sourceProcessIndex"][ev][i] < 0:
                    raise AssertionError(f"Bad ProductID components in event {ev}, lepton {i}")
                for validity, value in (("validDxy", "dxy"), ("validDz", "dz"), ("validSIP3D", "sip3d"), ("validIsolation", "iso03"), ("validMVA", "mvaRaw")):
                    valid = r[f"CtxLepton_{validity}"][ev][i]
                    x = r[f"CtxLepton_{value}"][ev][i]
                    if valid and (not math.isfinite(x) or x <= MISSING):
                        raise AssertionError(f"Invalid {value} marked valid in event {ev}, lepton {i}")
                    if not valid and x != MISSING:
                        raise AssertionError(f"Missing {value} lacks sentinel in event {ev}, lepton {i}")
                if r["CtxLepton_validIsolation"][ev][i]:
                    corrected_iso = r["CtxLepton_iso03FsrCorr"][ev][i]
                    if not math.isfinite(corrected_iso) or corrected_iso < 0.:
                        raise AssertionError(f"Invalid FSR-corrected isolation marked available in event {ev}, lepton {i}")
                elif r["CtxLepton_iso03FsrCorr"][ev][i] != MISSING:
                    raise AssertionError(f"Missing FSR-corrected isolation lacks sentinel in event {ev}, lepton {i}")
                if r["CtxLepton_passImpact"][ev][i] and not all(r[f"CtxLepton_{x}"][ev][i] for x in ("validDxy", "validDz", "validSIP3D")):
                    raise AssertionError(f"Invalid impact parameter passed selection in event {ev}, lepton {i}")
                kin = (pt(p4(r, "CtxLepton_bare", ev, i)) > (5 if typ == 0 else 7) and abs(eta(p4(r, "CtxLepton_bare", ev, i))) < (2.4 if typ == 0 else 2.5))
                impact = (all(r[f"CtxLepton_{x}"][ev][i] for x in ("validDxy", "validDz", "validSIP3D")) and abs(r["CtxLepton_dxy"][ev][i]) < .5 and abs(r["CtxLepton_dz"][ev][i]) < 1 and r["CtxLepton_sip3d"][ev][i] < 4)
                if bool(r["CtxLepton_passKinematic"][ev][i]) != kin or bool(r["CtxLepton_passImpact"][ev][i]) != impact:
                    raise AssertionError(f"Lepton kinematic/impact decision mismatch in event {ev}, lepton {i}")
                if typ == 0:
                    expected_id = (bool(r["CtxLepton_isPFMuon"][ev][i]) or bool(r["CtxLepton_highPtId"][ev][i])) and (bool(r["CtxLepton_isGlobalMuon"][ev][i]) or (bool(r["CtxLepton_isTrackerMuon"][ev][i]) and r["CtxLepton_matchedStations"][ev][i] > 0))
                    corrected_iso = r["CtxLepton_iso03FsrCorr"][ev][i]
                    expected_iso = (bool(r["CtxLepton_validIsolation"][ev][i]) and math.isfinite(corrected_iso)
                                    and corrected_iso >= 0. and corrected_iso < .35)
                else:
                    cat = r["CtxLepton_mvaCategory"][ev][i]
                    if r["CtxLepton_validMVA"][ev][i]:
                        ptcat = 0 if r["CtxLepton_rawPt"][ev][i] < 10 else 3
                        etacat = 0 if abs(r["CtxLepton_mvaEtaSC"][ev][i]) < .8 else (1 if abs(r["CtxLepton_mvaEtaSC"][ev][i]) < 1.479 else 2)
                        if cat != ptcat + etacat or not np.isclose(r["CtxLepton_mvaScore"][ev][i], math.tanh(r["CtxLepton_mvaRaw"][ev][i]), atol=2e-6):
                            raise AssertionError(f"Electron MVA category/transform mismatch in event {ev}, lepton {i}")
                    expected_id = bool(r["CtxLepton_validMVA"][ev][i]) and cat in range(6) and r["CtxLepton_mvaRaw"][ev][i] > MVA_CUTS[cat]
                    expected_iso = True  # No standalone electron isolation cut in CJLST HZZ.
                if bool(r["CtxLepton_passId"][ev][i]) != expected_id or bool(r["CtxLepton_passIsolation"][ev][i]) != expected_iso:
                    raise AssertionError(f"Lepton ID/isolation decision mismatch in event {ev}, lepton {i}")
                full = kin and impact and expected_id and expected_iso
                if bool(r["CtxLepton_passFull"][ev][i]) != full:
                    raise AssertionError(f"Lepton full selection mismatch in event {ev}, lepton {i}")
                relaxed = kin and impact and (typ == 1 or bool(r["CtxLepton_isGlobalMuon"][ev][i]) or (bool(r["CtxLepton_isTrackerMuon"][ev][i]) and r["CtxLepton_matchedStations"][ev][i] > 0))
                if bool(r["CtxLepton_passFSRAssociation"][ev][i]) != relaxed:
                    raise AssertionError(f"FSR relaxed-lepton decision mismatch in event {ev}, lepton {i}")

            # Each retained FSR row has valid event-local source and association indices.
            nfsr = len(r["CtxFSRPhoton_leptonIdx"][ev])
            if nfsr != r["CtxHiggsSummary_nFSRPhoton"][ev]:
                raise AssertionError(f"FSR count mismatch in event {ev}")
            chosen_by_lepton = {}
            used_packed = set()
            for j in range(nfsr):
                li, pi = r["CtxFSRPhoton_leptonIdx"][ev][j], r["CtxFSRPhoton_packedCandidateIdx"][ev][j]
                if not 0 <= li < nleps or not 0 <= pi < r["CtxHiggsSummary_nPackedPFCandidates"][ev] or pi in used_packed:
                    raise AssertionError(f"Bad/duplicate FSR reference in event {ev}, photon {j}")
                used_packed.add(pi)
                if r["CtxFSRPhoton_leptonType"][ev][j] != r["CtxLepton_sourceType"][ev][li]:
                    raise AssertionError(f"FSR type mismatch in event {ev}, photon {j}")
                if r["CtxFSRPhoton_relIso03"][ev][j] > 1.8 or r["CtxFSRPhoton_dR"][ev][j] <= .001 or r["CtxFSRPhoton_dR"][ev][j] >= .5 or r["CtxFSRPhoton_dROverEt2"][ev][j] >= .012:
                    raise AssertionError(f"FSR cuts failed in event {ev}, photon {j}")
                photon = p4(r, "CtxFSRPhoton_p4", ev, j)
                lepton = p4(r, "CtxLepton_bare", ev, li)
                actual_dr = delta_r(photon, lepton)
                if pt(photon) < 2 or abs(eta(photon)) > 2.4 or not np.isclose(actual_dr, r["CtxFSRPhoton_dR"][ev][j], atol=2e-5, rtol=2e-5) or not np.isclose(actual_dr / pt(photon) ** 2, r["CtxFSRPhoton_dROverEt2"][ev][j], atol=2e-5, rtol=2e-5):
                    raise AssertionError(f"FSR momentum or association diagnostics mismatch in event {ev}, photon {j}")
                if r["CtxFSRPhoton_isSelected"][ev][j]:
                    if li in chosen_by_lepton:
                        raise AssertionError(f"Multiple selected FSR photons for lepton in event {ev}")
                    chosen_by_lepton[li] = j
            for li in range(nleps):
                associated = [j for j, x in enumerate(r["CtxFSRPhoton_leptonIdx"][ev]) if x == li]
                expected = min(associated, key=lambda j: r["CtxFSRPhoton_dROverEt2"][ev][j]) if associated else -1
                actual = chosen_by_lepton.get(li, -1)
                if actual != expected:
                    raise AssertionError(f"FSR arbitration mismatch in event {ev}, lepton {li}")
            for i in range(nleps):
                fidx = r["CtxLepton_fsrPhotonIdx"][ev][i]
                if (fidx >= 0 and chosen_by_lepton.get(i) != fidx) or (fidx < 0 and i in chosen_by_lepton):
                    raise AssertionError(f"Nonreciprocal FSR link in event {ev}, lepton {i}")
                if r["CtxLepton_validIsolation"][ev][i]:
                    iso_raw = (r["CtxLepton_isoCharged"][ev][i] + max(0., r["CtxLepton_isoNeutral"][ev][i] + r["CtxLepton_isoPhoton"][ev][i] - .5 * r["CtxLepton_isoPU"][ev][i])) / pt(p4(r, "CtxLepton_bare", ev, i))
                    fsr_pt = 0.
                    lep_p4 = p4(r, "CtxLepton_bare", ev, i)
                    for fj, lep_idx in enumerate(r["CtxFSRPhoton_leptonIdx"][ev]):
                        if r["CtxFSRPhoton_isSelected"][ev][fj] and delta_r(lep_p4, p4(r, "CtxFSRPhoton_p4", ev, fj)) > .01 and delta_r(lep_p4, p4(r, "CtxFSRPhoton_p4", ev, fj)) < .3:
                            fsr_pt += pt(p4(r, "CtxFSRPhoton_p4", ev, fj))
                    corrected_iso = max(0., iso_raw - fsr_pt / pt(lep_p4))
                    if not np.isclose(r["CtxLepton_iso03FsrCorr"][ev][i], corrected_iso, atol=2e-5, rtol=2e-5):
                        raise AssertionError(f"FSR isolation subtraction mismatch in event {ev}, lepton {i}")
                for c in ("Px", "Py", "Pz", "Energy"):
                    base = p4(r, "CtxLepton_bare", ev, i)
                    dress = p4(r, "CtxLepton_dressed", ev, i)
                    photon = p4(r, "CtxFSRPhoton_p4", ev, fidx) if fidx >= 0 else (0., 0., 0., 0.)
                    comp = {"Px": 0, "Py": 1, "Pz": 2, "Energy": 3}[c]
                    close(dress[comp], base[comp] + photon[comp], f"event {ev} lepton {i} dressed {c}")

            nz = len(r["CtxZ_lepton1Idx"][ev])
            if nz != r["CtxHiggsSummary_nZ"][ev]:
                raise AssertionError(f"Z count mismatch in event {ev}")
            for zi in range(nz):
                a, b = r["CtxZ_lepton1Idx"][ev][zi], r["CtxZ_lepton2Idx"][ev][zi]
                if not (0 <= a < nleps and 0 <= b < nleps and a != b):
                    raise AssertionError(f"Bad Z lepton indices in event {ev}, Z {zi}")
                if r["CtxLepton_pdgId"][ev][a] != -r["CtxLepton_pdgId"][ev][b] or r["CtxLepton_charge"][ev][a] * r["CtxLepton_charge"][ev][b] >= 0:
                    raise AssertionError(f"Z is not OSSF in event {ev}, Z {zi}")
                if r["CtxLepton_charge"][ev][a] <= 0:
                    raise AssertionError(f"Z daughter ordering is not positive-charge first in event {ev}, Z {zi}")
                if not all(r["CtxLepton_passFull"][ev][x] for x in (a, b)):
                    raise AssertionError(f"Z daughter failed lepton selection in event {ev}, Z {zi}")
                zd = add(p4(r, "CtxLepton_dressed", ev, a), p4(r, "CtxLepton_dressed", ev, b))
                if not 12 < mass(zd) < 120:
                    raise AssertionError(f"Z mass outside strict window in event {ev}, Z {zi}")
                for typ in ("bare", "dressed"):
                    actual = p4(r, f"CtxZ_{typ}", ev, zi)
                    expected = add(p4(r, f"CtxLepton_{typ}", ev, a), p4(r, f"CtxLepton_{typ}", ev, b))
                    for x, y in zip(actual, expected): close(x, y, f"event {ev} Z {zi} {typ}")

            nh = len(r["CtxHiggs_z1Idx"][ev])
            if nh != r["CtxHiggsSummary_nHiggsPairings"][ev]:
                raise AssertionError(f"Higgs pairing count mismatch in event {ev}")
            selected = []
            z1s, z2s = [], []
            for hi in range(nh):
                z1, z2 = r["CtxHiggs_z1Idx"][ev][hi], r["CtxHiggs_z2Idx"][ev][hi]
                z1s.append(z1); z2s.append(z2)
                if z1 == z2 or not (0 <= z1 < nz and 0 <= z2 < nz):
                    raise AssertionError(f"Bad Z pairing in event {ev}, Higgs {hi}")
                pair1 = (r["CtxZ_lepton1Idx"][ev][z1], r["CtxZ_lepton2Idx"][ev][z1])
                pair2 = (r["CtxZ_lepton1Idx"][ev][z2], r["CtxZ_lepton2Idx"][ev][z2])
                if len(set(pair1 + pair2)) != 4:
                    raise AssertionError(f"Repeated Higgs constituent in event {ev}, Higgs {hi}")
                m1 = mass(p4(r, "CtxZ_dressed", ev, z1)); m2 = mass(p4(r, "CtxZ_dressed", ev, z2))
                expected_z1 = z2 if abs(m2 - Z_MASS) < abs(m1 - Z_MASS) else z1
                if z1 != expected_z1 or not 40 < m1 < 120:
                    raise AssertionError(f"Z1 assignment or mass boundary failed in event {ev}, Higgs {hi}")
                ids = pair1 + pair2
                bare = [p4(r, "CtxLepton_bare", ev, x) for x in ids]
                dressed = [p4(r, "CtxLepton_dressed", ev, x) for x in ids]
                pts = sorted((pt(x) for x in bare), reverse=True)
                exp_pt = pts[0] > 20 and pts[1] > 10
                exp_dr = all(delta_r(bare[a], bare[b]) > .02 for a in range(4) for b in range(a + 1, 4))
                exp_qcd = all(r["CtxLepton_charge"][ev][ids[a]] * r["CtxLepton_charge"][ev][ids[b]] >= 0 or mass(add(bare[a], bare[b])) > 4 for a in range(4) for b in range(a + 1, 4))
                exp_smart = True
                if len({abs(r["CtxLepton_pdgId"][ev][x]) for x in ids}) == 1:
                    if r["CtxLepton_pdgId"][ev][ids[0]] == -r["CtxLepton_pdgId"][ev][ids[2]]:
                        alt = [mass(add(dressed[0], dressed[2])), mass(add(dressed[1], dressed[3]))]
                    else:
                        alt = [mass(add(dressed[0], dressed[3])), mass(add(dressed[1], dressed[2]))]
                    alt.sort(key=lambda x: abs(x - Z_MASS))
                    exp_smart = not (abs(alt[0] - Z_MASS) < abs(m1 - Z_MASS) and alt[1] < 12)
                for col, expected in (("passLeptonPt", exp_pt), ("passMinDeltaR", exp_dr), ("passOppositeChargeMass", exp_qcd), ("passSmartCut", exp_smart)):
                    if bool(r[f"CtxHiggs_{col}"][ev][hi]) != expected:
                        raise AssertionError(f"{col} mismatch in event {ev}, Higgs {hi}")
                exp_selected = exp_pt and exp_dr and exp_qcd and exp_smart
                if bool(r["CtxHiggs_isSelected"][ev][hi]) != exp_selected:
                    raise AssertionError(f"Candidate selection mismatch in event {ev}, Higgs {hi}")
                if exp_selected: selected.append(hi)
                for typ in ("bare", "dressed"):
                    expected = add(p4(r, f"CtxZ_{typ}", ev, z1), p4(r, f"CtxZ_{typ}", ev, z2))
                    actual = p4(r, f"CtxHiggs_{typ}", ev, hi)
                    for x, y in zip(actual, expected): close(x, y, f"event {ev} Higgs {hi} {typ}")
                mh = mass(p4(r, "CtxHiggs_dressed", ev, hi))
                if bool(r["CtxHiggs_passM4l70"][ev][hi]) != (mh >= 70):
                    raise AssertionError(f"70 GeV baseline flag mismatch in event {ev}, Higgs {hi}")
                lo = r["CtxHiggsSummary_signalMassMin"][ev]; high = r["CtxHiggsSummary_signalMassMax"][ev]
                if bool(r["CtxHiggs_inHiggsSignalWindow"][ev][hi]) != (lo <= mh <= high):
                    raise AssertionError(f"Signal window flag mismatch in event {ev}, Higgs {hi}")
            if len(selected) != r["CtxHiggsSummary_nHiggsCandidates"][ev]:
                raise AssertionError(f"Selected Higgs count mismatch in event {ev}")
            best = choose_best(r, ev, selected, z1s, z2s)
            best_idx = r["CtxHiggsSummary_bestHiggsIdx"][ev]
            if best_idx != best:
                raise AssertionError(f"Best arbitration mismatch in event {ev}: {best_idx} vs {best}")
            flags = r["CtxHiggs_isBest"][ev]
            if sum(flags) != (1 if best >= 0 else 0) or any(bool(x) != (i == best) for i, x in enumerate(flags)):
                raise AssertionError(f"Best flags inconsistent in event {ev}")
    print(f"Validated HZZ reconstruction and table consistency for {tree.num_entries} events in {args.root_file}")


if __name__ == "__main__":
    main()
