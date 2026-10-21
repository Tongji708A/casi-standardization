"""Isolated X1/G-18 CAD diagnostic; never reads or changes real-vessel results.

Run through compute-jobs only. Exit zero means complete finite diagnostic output,
not validated archaeological geometry. Formal settings are frozen in PROTOCOL.md.
"""
import argparse
import hashlib
import importlib.util
import itertools
import json
import os
import platform
import sys
from pathlib import Path

import numpy as np
import scipy


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rotation(degrees):
    a = np.deg2rad(degrees)
    return np.array([[np.cos(a), 0., np.sin(a)], [0., 1., 0.],
                     [-np.sin(a), 0., np.cos(a)]])


def cloud(aspect, tilt, sampling, seed, smoke):
    rng = np.random.default_rng(seed)
    nt, na = (32, 4) if smoke else (64, 16)
    if sampling == 'grid':
        t = np.repeat((np.arange(nt) + .5) / nt, na)
        phi = np.tile(2 * np.pi * np.arange(na) / na + rng.uniform(0, 2*np.pi), nt)
    else:
        t, phi = rng.uniform(0, 1, nt*na), rng.uniform(0, 2*np.pi, nt*na)
    height = 2 * aspect
    radius = .4 + .6*t
    pts = np.column_stack((radius*np.cos(phi), radius*np.sin(phi), height*t))
    rot = rotation(tilt)
    return pts @ rot.T, rot @ np.array([0., 0., 1.]), rot @ np.array([0., 0., height/2]), t


def curve_metrics(prof, height):
    # Distance to the exact finite CAD generating segment in oracle (r,h) space.
    start = np.array([.4, -height/2])
    delta = np.array([.6, height])
    t = np.clip((prof-start) @ delta / (delta @ delta), 0., 1.)
    dist = np.linalg.norm(prof - (start + t[:, None]*delta), axis=1)
    return {'rms_to_cad_segment': float(np.sqrt(np.mean(dist**2))),
            'max_to_cad_segment': float(dist.max()),
            'start_to_top_endpoint': float(np.linalg.norm(prof[0] - (start+delta))),
            'end_to_bottom_endpoint': float(np.linalg.norm(prof[-1] - start)),
            'profile': prof.tolist()}


def run(out, smoke):
    root = Path(__file__).resolve().parents[2]
    src = root / 'code/exp_sue/casi_sue.py'
    if sha(src) != '6e9b003cb447029cdfc64d5140131b56ec8f95b5ace9a403b7f0905ccd5a2ab6':
        raise RuntimeError('Frozen current-source hash mismatch; do not silently test another version')
    spec = importlib.util.spec_from_file_location('casi_original', src)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    aspects = [.3, 1.8] if smoke else [.25, .6, 1.5]
    tilts = [23.] if smoke else [0., 37.]
    seeds = [2026101199] if smoke else [2026101101, 2026101102, 2026101103]
    rows = []
    for aspect, tilt, sampling, seed in itertools.product(aspects, tilts, ['grid', 'iid'], seeds):
        pts, axis, center, t = cloud(aspect, tilt, sampling, seed, smoke)
        height = 2*aspect
        c, a = module.frame(pts)
        # Undirected axis error; a sign flip is not itself an axis error.
        angle = float(np.degrees(np.arccos(np.clip(abs(a @ axis), 0., 1.))))
        r, h, _ = module.to_rh(pts, c, a)
        prof = module.profile_from_rh(r, h)
        oracle_r, oracle_h, _ = module.to_rh(pts, center, axis)
        oracle = module.profile_from_rh(oracle_r, oracle_h)
        expected_r = .4 + .6*t
        residual = float(max(np.max(abs(oracle_r-expected_r)), np.max(abs(oracle_h-height*(t-.5)))))
        if residual > 1e-10:
            raise RuntimeError('CAD generator/oracle coordinate identity failed')
        row = {'aspect_height_over_top_diameter': aspect, 'tilt_deg': tilt,
               'sampling': sampling, 'seed': seed, 'n_points': len(pts),
               'axis_error_deg': angle, 'estimated_axis': a.tolist(),
               'truth_axis': axis.tolist(), 'centroid_error': float(np.linalg.norm(c-center)),
               'oracle_identity_max_residual': residual,
               'covariance_eigenvalues': (np.linalg.eigvalsh((pts-c).T @ (pts-c))/len(pts)).tolist(),
               'continuous_covariance_eigenvalues_xyz': [.26, .26, height**2/12],
               'estimated_profile_returned': prof is not None,
               'oracle_profile_returned': oracle is not None,
               'oracle_profile_metrics': None if oracle is None else curve_metrics(oracle, height),
               # These coordinates use a different frame when the axis is wrong;
               # do not compare their curve distance with oracle physical error.
               'estimated_frame_profile': None if prof is None else prof.tolist()}
        rows.append(row)
        print(f'case {len(rows)} aspect={aspect} tilt={tilt} sampling={sampling} seed={seed} axis_deg={angle:.6f}', flush=True)
    expected = len(aspects)*len(tilts)*2*len(seeds)
    if len(rows) != expected:
        raise RuntimeError('Incomplete case matrix')
    payload = {'schema_version': 1, 'mode': 'smoke' if smoke else 'formal',
               'technical_status': 'complete', 'scientific_status': 'descriptive_only_not_validation_pass',
               'comment_ids': ['R2', 'G-18'], 'subset_of_plan': 'X1 CAD only',
               'n_cases': expected, 'cases': rows,
               'source_sha256': sha(src), 'driver_sha256': sha(Path(__file__).resolve()),
               'python': sys.version, 'numpy': np.__version__, 'scipy': scipy.__version__,
               'hostname': platform.node(), 'rcq_machine': os.getenv('RCQ_MACHINE'),
               'rcq_job': os.getenv('RCQ_JOB'),
               'limitations': ['Single zero-thickness conical-frustum family, not five archaeological classes.',
                               'No annotation, real data, scale treatment, GPA, bootstrap, or CASI inference.',
                               'All cases and failed extractions retained; no statistical pass/fail threshold.',
                               'Estimated-frame profiles cannot be treated as oracle-frame physical errors.']}
    encoded = json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False)
    out.mkdir(parents=True, exist_ok=True)
    (out/'axis_cad.json').write_text(encoded, encoding='utf-8')
    (out/'COMPLETE.json').write_text(json.dumps({'mode': payload['mode'], 'n_cases': expected,
        'sha256': sha(out/'axis_cad.json'), 'technical_complete': True,
        'scientific_pass': None}), encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--smoke', action='store_true')
    args = parser.parse_args()
    run(args.out, args.smoke)
