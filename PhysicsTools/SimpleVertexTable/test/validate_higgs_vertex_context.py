#!/usr/bin/env python3
"""Validate Phase D four-lepton vertex and Higgs-relative geometry tables."""

import argparse
import math

import awkward as ak
import numpy as np
import uproot
from covariance_validity import covariance_is_psd, run_regression_cases

MISSING = -9999.0
# Distances and uncertainties are in cm. 1e-7 cm is 0.001 micron and is
# approximately the float serialization scale for O(1 cm) coordinates.
ATOL = 1e-7
RTOL = 2e-5


def read_table(tree, table, columns):
    output = {}
    for column in columns.split():
        branch = f"{table}_{column}"
        if branch not in tree.keys():
            raise AssertionError(f"Missing branch: {branch}")
        output[column] = ak.to_list(tree[branch].array(library="ak"))
    return output


def read_singleton(tree, table, columns):
    output = {}
    for column in columns.split():
        branch = f"{table}_{column}"
        if branch not in tree.keys():
            raise AssertionError(f"Missing branch: {branch}")
        values = ak.to_list(tree[branch].array(library="ak"))
        scalars = []
        for event, value in enumerate(values):
            if isinstance(value, list):
                if len(value) != 1:
                    raise AssertionError(f"Expected singleton scalar in {branch}, event {event}")
                value = value[0]
            scalars.append(value)
        output[column] = scalars
    return output


def close(actual, expected, where):
    if not math.isfinite(actual) or not np.isclose(actual, expected, atol=ATOL, rtol=RTOL):
        raise AssertionError(f"Numerical mismatch at {where}: {actual} vs {expected}")


def covariance(row, prefix):
    p = f"{prefix}Cov" if prefix else "cov"
    return np.array([
        [row[f"{p}XX"], row[f"{p}XY"], row[f"{p}XZ"]],
        [row[f"{p}XY"], row[f"{p}YY"], row[f"{p}YZ"]],
        [row[f"{p}XZ"], row[f"{p}YZ"], row[f"{p}ZZ"]],
    ], dtype=float)


def covariance_psd(matrix):
    values = (matrix[0, 0], matrix[0, 1], matrix[0, 2],
              matrix[1, 1], matrix[1, 2], matrix[2, 2])
    return covariance_is_psd(values)


def is_value(value):
    return math.isfinite(value) and value > MISSING


def validate_file(path):
    run_regression_cases()
    with uproot.open(path) as source:
        tree = source["Events"]
        vertex = read_singleton(
            tree, "CtxHiggsVertex",
            "higgsIdx lepton0Idx lepton1Idx lepton2Idx lepton3Idx fitValid fitStatus nInputTracks nUsableTracks missingInputMask missingTrackMask invalidTrackMask duplicateTrackMask covarianceValid probabilityValid x y z covXX covXY covXZ covYY covYZ covZZ chi2 ndof probability",
        )
        summary = read_singleton(tree, "CtxHiggsSummary", "bestHiggsIdx nSourceMuons nSourceElectrons")
        leptons = read_table(tree, "CtxLepton", "sourceType sourceIdx sourceProcessIndex sourceProductIndex")
        zeds = read_table(tree, "CtxZ", "lepton1Idx lepton2Idx")
        higgs = read_table(tree, "CtxHiggs", "z1Idx z2Idx isBest")
        tracks = read_table(
            tree, "CtxTrackHiggs",
            "trackIdx higgsVertexValid dxy dz dxyValid dzValid dxyTrackError dxyErrorInclusive dzTrackError dzErrorInclusive dxyTrackErrorValid dxyErrorInclusiveValid dzTrackErrorValid dzErrorInclusiveValid ip3d ip3dTrackError ip3dErrorInclusive ip3dSignificance ip3dValid ip3dTrackErrorValid ip3dErrorInclusiveValid ip3dSignificanceValid higgsOverlapValid isHiggsLeptonTrack higgsOverlapAmbiguous higgsOverlapCollision nHiggsLeptonMatches",
        )
        seeds = read_table(
            tree, "Seed",
            "rank trk1Idx trk2Idx vtxFitValid vtxCovarianceValid vtxX vtxY vtxZ vtxCovXX vtxCovXY vtxCovXZ vtxCovYY vtxCovYZ vtxCovZZ vtxSigmaX vtxSigmaY vtxSigmaZ vtxLxyValid vtxLxyErr vtxLxySig vtxSignedLxyValid vtxSignedLxySig vtxL3DValid vtxL3DErr vtxL3DSig vtxPerpendicularValid vtxPerpDisplacementSig pt eta phi",
        )
        seed_geometry = read_table(
            tree, "CtxSeedHiggs",
            "seedIdx rank higgsIdx trk1Idx trk2Idx positionValid uncertaintyValid lxyErrorValid l3dErrorValid lxy lxyError lxySignificance l3d l3dError l3dSignificance cosPointing2D cosPointing3D cosPointing2DValid cosPointing3DValid higgsOverlapValid hasHiggsLeptonTrack hasAmbiguousHiggsLeptonOverlap hasHiggsLeptonCollision higgsLeptonTrackMask ambiguousHiggsLeptonMask higgsLeptonCollisionMask",
        )
        links = read_table(
            tree, "CtxLeptonTrackLink",
            "ctxLeptonIdx filteredTrackIdx exactMatchValid isAmbiguous trackMappingValid filteredMappingValid nLeptonsOnFilteredTrack",
        )
        graph_tracks = read_table(tree, "track", "pt")

        for event in range(tree.num_entries):
            v = {name: values[event] for name, values in vertex.items()}
            nleptons = len(leptons["sourceIdx"][event])
            nz = len(zeds["lepton1Idx"][event])
            nhiggs = len(higgs["isBest"][event])
            ntracks = len(graph_tracks["pt"][event])
            nseeds = len(seeds["rank"][event])
            seed_cov_valid = []
            for row in range(nseeds):
                raw_cov = tuple(seeds[name][event][row] for name in
                                ("vtxCovXX", "vtxCovXY", "vtxCovXZ", "vtxCovYY", "vtxCovYZ", "vtxCovZZ"))
                fit_ok = bool(seeds["vtxFitValid"][event][row])
                cov_ok = bool(seeds["vtxCovarianceValid"][event][row])
                if fit_ok:
                    if not all(math.isfinite(value) for value in raw_cov):
                        raise AssertionError(f"Fitted seed covariance is nonfinite in event {event}, row {row}")
                    expected_cov_ok = covariance_is_psd(raw_cov)
                    if cov_ok != expected_cov_ok:
                        raise AssertionError(f"Seed covariance validity disagrees with serialized float32 matrix in event {event}, row {row}")
                else:
                    if cov_ok or any(value != MISSING for value in raw_cov):
                        raise AssertionError(f"Unfitted seed has covariance validity/data in event {event}, row {row}")
                    expected_cov_ok = False
                seed_cov_valid.append(expected_cov_ok)
                if not expected_cov_ok:
                    for name in ("vtxSigmaX", "vtxSigmaY", "vtxSigmaZ", "vtxLxyErr", "vtxLxySig",
                                 "vtxSignedLxySig", "vtxL3DErr", "vtxL3DSig", "vtxPerpDisplacementSig"):
                        if seeds[name][event][row] != MISSING:
                            raise AssertionError(f"Covariance-invalid seed has nonmissing {name} in event {event}, row {row}")
                    for name in ("vtxLxyValid", "vtxSignedLxyValid", "vtxL3DValid", "vtxPerpendicularValid"):
                        if seeds[name][event][row]:
                            raise AssertionError(f"Covariance-invalid seed has {name}=1 in event {event}, row {row}")
            if len(tracks["trackIdx"][event]) != ntracks:
                raise AssertionError(f"CtxTrackHiggs row count differs from track table in event {event}")
            if len(seed_geometry["seedIdx"][event]) != nseeds:
                raise AssertionError(f"CtxSeedHiggs row count differs from Seed table in event {event}")

            best_idx = int(summary["bestHiggsIdx"][event])
            if v["higgsIdx"] != best_idx and v["fitStatus"] != 0:
                raise AssertionError(f"CtxHiggsVertex best candidate mismatch in event {event}")
            if best_idx >= 0 and v["fitStatus"] != 0:
                if best_idx >= nhiggs or not higgs["isBest"][event][best_idx]:
                    raise AssertionError(f"Invalid best CtxHiggs reference in event {event}")
                hrow = best_idx
                z_indices = [higgs["z1Idx"][event][hrow], higgs["z2Idx"][event][hrow]]
                expected_leptons = []
                candidate_refs_valid = True
                for zi in z_indices:
                    if zi < 0 or zi >= nz:
                        candidate_refs_valid = False
                        continue
                    expected_leptons.extend((zeds["lepton1Idx"][event][zi], zeds["lepton2Idx"][event][zi]))
                actual_leptons = [v[f"lepton{i}Idx"] for i in range(4)]
                candidate_refs_valid = candidate_refs_valid and len(expected_leptons) == 4 and all(
                    0 <= li < nleptons for li in expected_leptons)
                if candidate_refs_valid and actual_leptons != expected_leptons:
                    raise AssertionError(f"CtxHiggsVertex constituent references disagree in event {event}")
                if candidate_refs_valid and len(set(expected_leptons)) != 4 and v["fitStatus"] != 2:
                    raise AssertionError(f"Repeated Higgs constituent references lack fitStatus=2 in event {event}")
                if not candidate_refs_valid and v["fitStatus"] != 2:
                    raise AssertionError(f"Invalid Higgs/Z/lepton references lack fitStatus=2 in event {event}")
                if candidate_refs_valid and len(set(expected_leptons)) == 4:
                    for li in expected_leptons:
                        if not 0 <= li < nleptons:
                            raise AssertionError(f"Best Higgs has invalid CtxLepton reference in event {event}")
                        typ = leptons["sourceType"][event][li]
                        key = leptons["sourceIdx"][event][li]
                        limit = summary["nSourceMuons"][event] if typ == 0 else summary["nSourceElectrons"][event]
                        if typ not in (0, 1) or not 0 <= key < limit:
                            raise AssertionError(f"Invalid original PAT lepton reference in event {event}, row {li}")
                        if (leptons["sourceProcessIndex"][event][li] < 0 or
                                leptons["sourceProductIndex"][event][li] <= 0):
                            raise AssertionError(f"Invalid PAT ProductID components in event {event}, row {li}")
            elif any(v[f"lepton{i}Idx"] != -1 for i in range(4)):
                raise AssertionError(f"Missing Higgs candidate has nonmissing lepton references in event {event}")

            fit_valid = bool(v["fitValid"])
            status = int(v["fitStatus"])
            essential_missing = int(v["missingInputMask"]) & 0x1F
            if status == 0 and not essential_missing:
                raise AssertionError(f"Missing-input status has no essential missing-input bit in event {event}")
            if status == 1 and (best_idx >= 0 or essential_missing):
                raise AssertionError(f"No-best status disagrees with Higgs inputs/candidate in event {event}")
            if fit_valid:
                if status != 8 or v["nInputTracks"] != 4 or v["nUsableTracks"] != 4:
                    raise AssertionError(f"Successful fit has inconsistent status/counts in event {event}")
                if v["missingTrackMask"] or v["invalidTrackMask"] or v["duplicateTrackMask"]:
                    raise AssertionError(f"Successful fit has track diagnostic masks set in event {event}")
                if best_idx < 0 or len(set(v[f"lepton{i}Idx"] for i in range(4))) != 4:
                    raise AssertionError(f"Successful fit lacks four distinct Higgs leptons in event {event}")
                if any(not is_value(v[name]) for name in ("x", "y", "z", "chi2", "ndof")) or v["chi2"] < 0. or v["ndof"] <= 0.:
                    raise AssertionError(f"Successful fit has invalid position/quality in event {event}")
                matrix = covariance(v, "")
                serialized_cov_values = [v[name] for name in ("covXX", "covXY", "covXZ", "covYY", "covYZ", "covZZ")]
                if any(value == MISSING for value in serialized_cov_values) and not all(
                        value == MISSING for value in serialized_cov_values):
                    raise AssertionError(f"Serialized covariance is only partially missing in event {event}")
                serialized_cov_finite = all(math.isfinite(value) and value != MISSING for value in serialized_cov_values)
                serialized_cov_valid = serialized_cov_finite and covariance_psd(matrix)
                if bool(v["covarianceValid"]) != serialized_cov_valid:
                    raise AssertionError(f"Serialized covariance validity disagrees with producer in event {event}")
                if v["probabilityValid"] and not (0. <= v["probability"] <= 1.):
                    raise AssertionError(f"Invalid fit probability in event {event}")
                if not v["probabilityValid"] and v["probability"] != MISSING:
                    raise AssertionError(f"Invalid fit probability lacks sentinel in event {event}")
            else:
                if status == 8 or v["covarianceValid"] or v["probabilityValid"]:
                    raise AssertionError(f"Invalid fit has success validity flags in event {event}")
                if any(v[name] != MISSING for name in ("x", "y", "z", "chi2", "ndof", "probability")):
                    raise AssertionError(f"Invalid fit lacks numeric sentinels in event {event}")
                if any(v[name] != MISSING for name in ("covXX", "covXY", "covXZ", "covYY", "covYZ", "covZZ")):
                    raise AssertionError(f"Invalid fit lacks covariance sentinels in event {event}")
                if any(tracks[name][event][i] for name in
                       ("dxyValid", "dzValid", "dxyTrackErrorValid", "dxyErrorInclusiveValid",
                        "dzTrackErrorValid", "dzErrorInclusiveValid", "ip3dValid", "ip3dTrackErrorValid",
                        "ip3dErrorInclusiveValid", "ip3dSignificanceValid")
                       for i in range(ntracks)):
                    raise AssertionError(f"Invalid Higgs fit produced valid track geometry in event {event}")

            for row in range(ntracks):
                if tracks["trackIdx"][event][row] != row:
                    raise AssertionError(f"CtxTrackHiggs index is not row-aligned in event {event}, row {row}")
                if tracks["higgsVertexValid"][event][row] != int(fit_valid):
                    raise AssertionError(f"Track geometry fit-valid flag disagrees in event {event}, row {row}")
                if fit_valid and not v["covarianceValid"] and any(tracks[name][event][row] for name in
                        ("dxyErrorInclusiveValid", "dzErrorInclusiveValid", "ip3dErrorInclusiveValid", "ip3dSignificanceValid")):
                    raise AssertionError(f"Vertex-inclusive track error uses invalid Higgs covariance in event {event}, row {row}")
                pairs = (
                    ("dxyValid", "dxy", False), ("dzValid", "dz", False),
                    ("dxyTrackErrorValid", "dxyTrackError", True),
                    ("dxyErrorInclusiveValid", "dxyErrorInclusive", True),
                    ("dzTrackErrorValid", "dzTrackError", True),
                    ("dzErrorInclusiveValid", "dzErrorInclusive", True),
                    ("ip3dValid", "ip3d", False), ("ip3dTrackErrorValid", "ip3dTrackError", True),
                    ("ip3dErrorInclusiveValid", "ip3dErrorInclusive", True),
                    ("ip3dSignificanceValid", "ip3dSignificance", False),
                )
                for flag, value, nonnegative in pairs:
                    number = tracks[value][event][row]
                    if tracks[flag][event][row]:
                        if not is_value(number) or (nonnegative and number < 0.):
                            raise AssertionError(f"{value} validity disagrees with value in event {event}, row {row}")
                    elif number != MISSING:
                        raise AssertionError(f"Invalid {value} lacks sentinel in event {event}, row {row}")
                if tracks["ip3dSignificanceValid"][event][row]:
                    if not tracks["ip3dValid"][event][row] or not tracks["ip3dErrorInclusiveValid"][event][row]:
                        raise AssertionError(f"3D significance lacks valid numerator/error in event {event}, row {row}")
                    close(tracks["ip3dSignificance"][event][row],
                          tracks["ip3d"][event][row] / tracks["ip3dErrorInclusive"][event][row],
                          f"track IP significance event={event} row={row}")

            # Reconstruct conservative exact constituent overlap from Phase C.
            constituents = set()
            if best_idx >= 0:
                constituents = {v[f"lepton{i}Idx"] for i in range(4)}
                constituents.discard(-1)
            mapped_leptons_by_track, unique_by_track, ambiguous_by_track, collision_by_track = {}, {}, {}, {}
            for row, li in enumerate(links["ctxLeptonIdx"][event]):
                track_idx = links["filteredTrackIdx"][event][row]
                if not 0 <= li < nleptons:
                    raise AssertionError(f"Phase C link has invalid lepton row in event {event}, link row {row}")
                if track_idx >= ntracks:
                    raise AssertionError(f"Phase C link has out-of-range filtered track in event {event}, link row {row}")
                if track_idx < -1:
                    raise AssertionError(f"Phase C link has invalid negative filtered track in event {event}, link row {row}")
                exact = bool(links["exactMatchValid"][event][row])
                if exact and track_idx >= 0:
                    mapped_leptons_by_track.setdefault(track_idx, set()).add(li)
                if not exact or track_idx < 0 or li not in constituents:
                    continue
                multiplicity = int(links["nLeptonsOnFilteredTrack"][event][row])
                if bool(links["isAmbiguous"][event][row]):
                    ambiguous_by_track.setdefault(track_idx, set()).add(li)
                if multiplicity > 1:
                    collision_by_track.setdefault(track_idx, set()).add(li)
                conservative_match = (
                    not bool(links["isAmbiguous"][event][row]) and
                    bool(links["trackMappingValid"][event][row]) and
                    bool(links["filteredMappingValid"][event][row]) and
                    multiplicity == 1
                )
                if conservative_match:
                    unique_by_track.setdefault(track_idx, set()).add(li)
            for row, track_idx in enumerate(links["filteredTrackIdx"][event]):
                expected_multiplicity = len(mapped_leptons_by_track.get(track_idx, set())) if track_idx >= 0 and links["exactMatchValid"][event][row] else 0
                if links["nLeptonsOnFilteredTrack"][event][row] != expected_multiplicity:
                    raise AssertionError(f"Phase C.1 filtered-track multiplicity mismatch in event {event}, link row {row}")
            overlap_inputs_available = (int(v["missingInputMask"]) & ((1 << 5) | (1 << 6))) == 0
            overlap_valid_expected = (v["higgsIdx"] >= 0 and len(constituents) == 4 and
                                     overlap_inputs_available)
            for row in range(ntracks):
                if bool(tracks["higgsOverlapValid"][event][row]) != overlap_valid_expected:
                    raise AssertionError(f"Track overlap validity mismatch in event {event}, row {row}")
                track_idx = row
                expected_unique = unique_by_track.get(track_idx, set())
                expected_ambiguous = ambiguous_by_track.get(track_idx, set())
                expected_collision = collision_by_track.get(track_idx, set())
                if bool(tracks["isHiggsLeptonTrack"][event][row]) != bool(expected_unique):
                    raise AssertionError(f"Exact Higgs-lepton overlap mismatch in event {event}, row {row}")
                if bool(tracks["higgsOverlapAmbiguous"][event][row]) != bool(expected_ambiguous):
                    raise AssertionError(f"Ambiguous Higgs-lepton overlap mismatch in event {event}, row {row}")
                if bool(tracks["higgsOverlapCollision"][event][row]) != bool(expected_collision):
                    raise AssertionError(f"Higgs-lepton collision diagnostic mismatch in event {event}, row {row}")
                if tracks["nHiggsLeptonMatches"][event][row] != len(expected_unique):
                    raise AssertionError(f"Higgs-lepton multiplicity mismatch in event {event}, row {row}")

            for row in range(nseeds):
                if seed_geometry["seedIdx"][event][row] != row:
                    raise AssertionError(f"CtxSeedHiggs index is not row-aligned in event {event}, row {row}")
                for col in ("rank", "trk1Idx", "trk2Idx"):
                    if seed_geometry[col][event][row] != seeds[col][event][row]:
                        raise AssertionError(f"CtxSeedHiggs {col} reference mismatch in event {event}, row {row}")
                if seed_geometry["higgsIdx"][event][row] != v["higgsIdx"]:
                    raise AssertionError(f"CtxSeedHiggs Higgs reference mismatch in event {event}, row {row}")
                seed_fit_valid = bool(seeds["vtxFitValid"][event][row])
                position_expected = fit_valid and seed_fit_valid
                if bool(seed_geometry["positionValid"][event][row]) != position_expected:
                    raise AssertionError(f"Seed displacement validity mismatch in event {event}, row {row}")
                trk_indices = (seeds["trk1Idx"][event][row], seeds["trk2Idx"][event][row])
                refs_valid = all(0 <= idx < ntracks for idx in trk_indices)
                if not refs_valid:
                    raise AssertionError(f"Seed has invalid filtered track references in event {event}, row {row}")
                expected_seed_overlap_valid = overlap_valid_expected and refs_valid
                if bool(seed_geometry["higgsOverlapValid"][event][row]) != expected_seed_overlap_valid:
                    raise AssertionError(f"Seed overlap validity mismatch in event {event}, row {row}")
                expected_mask = 0
                expected_ambiguous_mask = 0
                expected_collision_mask = 0
                if refs_valid:
                    for slot, idx in enumerate(trk_indices):
                        if tracks["isHiggsLeptonTrack"][event][idx]:
                            expected_mask |= 1 << slot
                        if tracks["higgsOverlapAmbiguous"][event][idx]:
                            expected_ambiguous_mask |= 1 << slot
                        if tracks["higgsOverlapCollision"][event][idx]:
                            expected_collision_mask |= 1 << slot
                if seed_geometry["higgsLeptonTrackMask"][event][row] != expected_mask:
                    raise AssertionError(f"Seed exact-overlap mask mismatch in event {event}, row {row}")
                if seed_geometry["ambiguousHiggsLeptonMask"][event][row] != expected_ambiguous_mask:
                    raise AssertionError(f"Seed ambiguous-overlap mask mismatch in event {event}, row {row}")
                if seed_geometry["higgsLeptonCollisionMask"][event][row] != expected_collision_mask:
                    raise AssertionError(f"Seed collision mask mismatch in event {event}, row {row}")
                if bool(seed_geometry["hasHiggsLeptonTrack"][event][row]) != bool(expected_mask):
                    raise AssertionError(f"Seed overlap flag mismatch in event {event}, row {row}")
                if bool(seed_geometry["hasAmbiguousHiggsLeptonOverlap"][event][row]) != bool(expected_ambiguous_mask):
                    raise AssertionError(f"Seed ambiguous-overlap flag mismatch in event {event}, row {row}")
                if bool(seed_geometry["hasHiggsLeptonCollision"][event][row]) != bool(expected_collision_mask):
                    raise AssertionError(f"Seed collision flag mismatch in event {event}, row {row}")
                if not position_expected:
                    if any(seed_geometry[name][event][row] for name in
                           ("uncertaintyValid", "lxyErrorValid", "l3dErrorValid",
                            "cosPointing2DValid", "cosPointing3DValid")):
                        raise AssertionError(f"Invalid seed position has valid derived geometry in event {event}, row {row}")
                    for col in ("lxy", "lxyError", "lxySignificance", "l3d", "l3dError", "l3dSignificance", "cosPointing2D", "cosPointing3D"):
                        if seed_geometry[col][event][row] != MISSING:
                            raise AssertionError(f"Invalid seed geometry lacks {col} sentinel in event {event}, row {row}")
                    continue

                dx = seeds["vtxX"][event][row] - v["x"]
                dy = seeds["vtxY"][event][row] - v["y"]
                dz = seeds["vtxZ"][event][row] - v["z"]
                lxy = math.hypot(dx, dy)
                l3d = math.sqrt(dx * dx + dy * dy + dz * dz)
                close(seed_geometry["lxy"][event][row], lxy, f"seed lxy event={event} row={row}")
                close(seed_geometry["l3d"][event][row], l3d, f"seed l3d event={event} row={row}")
                pt = seeds["pt"][event][row]
                eta = seeds["eta"][event][row]
                phi = seeds["phi"][event][row]
                px, py, pz = pt * math.cos(phi), pt * math.sin(phi), pt * math.sinh(eta)
                momentum = math.sqrt(px * px + py * py + pz * pz)
                if seed_geometry["cosPointing2DValid"][event][row]:
                    close(seed_geometry["cosPointing2D"][event][row],
                          max(-1., min(1., (dx * px + dy * py) / (lxy * pt))),
                          f"seed cos2D event={event} row={row}")
                elif seed_geometry["cosPointing2D"][event][row] != MISSING:
                    raise AssertionError(f"Invalid 2D cosine lacks sentinel in event {event}, row {row}")
                if seed_geometry["cosPointing3DValid"][event][row]:
                    close(seed_geometry["cosPointing3D"][event][row],
                          max(-1., min(1., (dx * px + dy * py + dz * pz) / (l3d * momentum))),
                          f"seed cos3D event={event} row={row}")
                elif seed_geometry["cosPointing3D"][event][row] != MISSING:
                    raise AssertionError(f"Invalid 3D cosine lacks sentinel in event {event}, row {row}")

                seed_cov = covariance({
                    "vtxCovXX": seeds["vtxCovXX"][event][row], "vtxCovXY": seeds["vtxCovXY"][event][row],
                    "vtxCovXZ": seeds["vtxCovXZ"][event][row], "vtxCovYY": seeds["vtxCovYY"][event][row],
                    "vtxCovYZ": seeds["vtxCovYZ"][event][row], "vtxCovZZ": seeds["vtxCovZZ"][event][row],
                }, "vtx")
                higgs_cov = covariance(v, "")
                covs_valid = (seed_cov_valid[row] and
                              bool(v["covarianceValid"]) and covariance_psd(higgs_cov))
                expected_uncertainty = False
                expected_lxy_valid = expected_l3d_valid = False
                if covs_valid and lxy > 0. and l3d > 0.:
                    total_cov = seed_cov + higgs_cov
                    uxy = np.array([dx / lxy, dy / lxy, 0.])
                    u3d = np.array([dx / l3d, dy / l3d, dz / l3d])
                    var_xy = float(uxy @ total_cov @ uxy)
                    var_3d = float(u3d @ total_cov @ u3d)
                    expected_lxy_valid = var_xy > 0. and math.isfinite(var_xy)
                    expected_l3d_valid = var_3d > 0. and math.isfinite(var_3d)
                    expected_uncertainty = expected_lxy_valid and expected_l3d_valid
                    if expected_lxy_valid:
                        error = math.sqrt(var_xy)
                        close(seed_geometry["lxyError"][event][row], error, f"seed lxy error event={event} row={row}")
                        close(seed_geometry["lxySignificance"][event][row], lxy / error, f"seed lxy sig event={event} row={row}")
                    if expected_l3d_valid:
                        error = math.sqrt(var_3d)
                        close(seed_geometry["l3dError"][event][row], error, f"seed l3d error event={event} row={row}")
                        close(seed_geometry["l3dSignificance"][event][row], l3d / error, f"seed l3d sig event={event} row={row}")
                if bool(seed_geometry["lxyErrorValid"][event][row]) != expected_lxy_valid:
                    raise AssertionError(f"Seed lxy uncertainty validity mismatch in event {event}, row {row}")
                if bool(seed_geometry["l3dErrorValid"][event][row]) != expected_l3d_valid:
                    raise AssertionError(f"Seed l3d uncertainty validity mismatch in event {event}, row {row}")
                if bool(seed_geometry["uncertaintyValid"][event][row]) != expected_uncertainty:
                    raise AssertionError(f"Seed uncertainty validity mismatch in event {event}, row {row}")
                for flag, columns in ((expected_lxy_valid, ("lxyError", "lxySignificance")),
                                      (expected_l3d_valid, ("l3dError", "l3dSignificance"))):
                    if not flag and any(seed_geometry[col][event][row] != MISSING for col in columns):
                        raise AssertionError(f"Invalid seed displacement error lacks sentinels in event {event}, row {row}")

    print(f"Validated Phase D Higgs vertex geometry in {tree.num_entries} events")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("root_file")
    args = parser.parse_args()
    validate_file(args.root_file)


if __name__ == "__main__":
    main()
