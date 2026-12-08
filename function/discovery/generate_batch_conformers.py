"""Generate every selected ligand in one batch, in one resumable worker."""
import argparse
import ctypes
import csv
import fcntl
import json
import os
from pathlib import Path
import shutil
import tempfile
import sys

# Load realm_env's C++ runtime before CDPKit or RDKit compiled extensions.
# Some compute nodes otherwise select an incompatible system libstdc++.
_cxx_runtime = Path(sys.prefix)/'lib/libstdc++.so.6'
if _cxx_runtime.is_file():
    ctypes.CDLL(str(_cxx_runtime), mode=ctypes.RTLD_GLOBAL)

from utils import create_test_params_dir, generate_and_add_conformers_to_test_params
from rosetta_conformer_jobs import parameter_names


def selected_ligands(batch_file, top_list, selected_file=None):
    with Path(batch_file).open(newline='') as handle:
        source = [row for row in csv.reader(handle) if row]
    if any(len(row) != 4 for row in source):
        raise ValueError(f'Invalid batch manifest: {batch_file}')
    if selected_file:
        with Path(selected_file).open(newline='') as handle:
            selected = [row for row in csv.reader(handle) if row]
        original = {tuple(row) for row in source}
        if any(tuple(row) not in original for row in selected):
            raise ValueError('Selected manifest contains a ligand outside this batch')
    else:
        with Path(top_list).open(newline='') as handle:
            wanted = {row['ligand'] for row in csv.DictReader(handle)}
        selected = [row for row in source if row[0] in wanted]
    if len({row[0] for row in selected}) != len(selected):
        raise ValueError('Duplicate selected ligands in batch')
    return [(name, int(conf), chunk, subchunk) for name, conf, chunk, subchunk in selected]


def generate_batch(args):
    batch = Path(args.batch_dir)
    selected = selected_ligands(args.batch_file, args.top_list, args.selected_file)
    batch.mkdir(parents=True, exist_ok=True)
    failed, generated, resumed = [], 0, 0
    with (batch/'.generate_conformers.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        print(f'One worker processing all {len(selected)} selected ligands in {batch.name}', flush=True)
        for position, ligand in enumerate(selected, 1):
            name = ligand[0]
            final = batch/'round2'/name
            marker = final/'.conformers_ok'
            if marker.is_file():
                try:
                    parameter_names(final/'test_params')
                    resumed += 1
                    continue
                except (OSError, ValueError):
                    marker.unlink()
            try:
                # CDPKit and parameter conversion write on node-local storage.
                with tempfile.TemporaryDirectory(prefix='cdpkit-batch-', dir='/tmp') as directory:
                    scratch = Path(directory)
                    (scratch/'round1').symlink_to((batch/'round1').resolve(), target_is_directory=True)
                    create_test_params_dir([ligand], str(scratch), args.realm, args.enamine,
                                           round_name='round2', source_round='round1')
                    ok = generate_and_add_conformers_to_test_params(
                        str(scratch), [ligand], args.realm, args.enamine,
                        num_conformers=args.num_conformers, tmp_root=str(scratch),
                        round_name='round2', source_round='round1', conformator_sif=args.sif or None)
                    if not ok:
                        raise RuntimeError('CDPKit did not generate conformers')
                    staged = scratch/'round2'/name/'test_params'
                    names = parameter_names(staged)
                    if any((staged/entry).stat().st_size == 0 for entry in names):
                        raise ValueError('Empty generated parameter file')
                    final.mkdir(parents=True, exist_ok=True)
                    shutil.copytree(staged, final/'test_params', dirs_exist_ok=True)
                    parameter_names(final/'test_params')
                    partial = marker.with_suffix('.partial')
                    partial.write_text(json.dumps(dict(requested=args.num_conformers,
                                                       parameter_files=len(names)))+'\n')
                    partial.replace(marker)
                    generated += 1
            except Exception as error:
                failed.append(name)
                print(f'ERROR {name}: {error}', flush=True)
            print(f'Batch progress {position}/{len(selected)}; generated={generated}, '
                  f'resumed={resumed}, failed={len(failed)}', flush=True)
        if failed:
            raise RuntimeError(f'{len(failed)} ligands failed: {failed[:20]}; batch remains incomplete')
        for path in (args.ready, args.done):
            Path(path).touch()
        print(f'Complete: all {len(selected)} selected ligands have conformers', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('batch-dir', 'batch-file', 'top-list', 'realm', 'enamine', 'ready', 'done'):
        parser.add_argument('--'+name, required=True)
    parser.add_argument('--selected-file', default='')
    parser.add_argument('--sif', default='')
    parser.add_argument('--num-conformers', type=int, required=True)
    args = parser.parse_args()
    if args.num_conformers < 1:
        parser.error('num-conformers must be positive')
    os.umask(0o027)
    # Fail before iterating the batch if a shared runtime dependency is broken.
    from rdkit import Chem
    import CDPL.ConfGen
    generate_batch(args)


if __name__ == '__main__':
    main()
