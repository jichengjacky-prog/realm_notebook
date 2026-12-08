"""Filter round-2 inputs by ligand heteroatom count with bounded shared I/O."""
import argparse
from collections import Counter, deque
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import time


def atom_elements(path):
    elements = {}
    for line in Path(path).read_text().splitlines():
        fields = line.split('#', 1)[0].split()
        if fields and fields[0] != 'NAME':
            elements[fields[0]] = fields[1].upper()
    if not elements or elements.get('Cl') != 'CL':
        raise ValueError('Invalid Rosetta atom-property table')
    return elements


def count_heteroatoms(path, elements):
    """Count physical atoms other than C/H; halogens count, virtual atoms do not."""
    names = set()
    count = 0
    with Path(path).open() as handle:
        for line in handle:
            fields = line.split()
            if not fields or fields[0] != 'ATOM':
                continue
            if len(fields) < 3 or fields[1] in names:
                raise ValueError(f'Invalid/duplicate atom in {path}')
            names.add(fields[1])
            element = elements[fields[2]]
            if element not in ('C', 'H', 'X'):
                count += 1
    if not names:
        raise ValueError(f'No atoms in {path}')
    return count


def build(args):
    started = time.monotonic()
    run, inputs, output, checkpoints = map(Path, (args.run_dir, args.inputs_dir, args.output_dir, args.checkpoint_dir))
    source = inputs/'ligands.csv'
    elements = atom_elements(args.atom_properties)
    signature = hashlib.sha256(source.read_bytes()+Path(args.atom_properties).read_bytes()+
                               str(args.min_heteroatoms).encode()).hexdigest()
    checkpoints.mkdir(parents=True, exist_ok=True)
    signature_file = checkpoints/'signature.txt'
    if signature_file.exists() and signature_file.read_text().strip() != signature:
        raise ValueError('Checkpoint inputs differ from this request')
    signature_file.write_text(signature+'\n')
    if output.exists():
        raise ValueError(f'Output already exists: {output}')
    staging = output.with_name(output.name+'.partial')
    (staging/'manifests').mkdir(parents=True, exist_ok=True)
    files = sorted((inputs/'manifests').glob('batch_*.txt'), key=lambda p:int(p.stem.split('_')[-1]))
    if not files:
        raise ValueError('No input manifests')
    def scan(path):
        checkpoint = checkpoints/(path.stem+'.json')
        if checkpoint.exists():
            return json.loads(checkpoint.read_text())
        with path.open(newline='') as handle:
            rows = [row for row in csv.reader(handle) if row]
        results = []
        for row in rows:
            name, conf, _, _ = row
            if Path(name).name != name or name in ('.', '..'):
                raise ValueError('Invalid ligand name')
            params = run/'tmp'/path.stem/'round1'/name/'test_params'/f'{name}_{conf}.params'
            results.append([row, count_heteroatoms(params, elements)])
        partial = checkpoint.with_suffix('.partial')
        partial.write_text(json.dumps(results)+'\n');partial.replace(checkpoint)
        return results
    retained, seen = {}, set()
    counts, distribution = [], Counter()
    excluded = 0
    with ThreadPoolExecutor(max_workers=args.workers) as pool, (staging/'excluded_ligands.csv').open('w', newline='') as audit:
        rejected = csv.writer(audit);rejected.writerow(['ligand','heteroatom_count','batch'])
        pending = deque(pool.submit(scan, path) for path in files[:args.workers])
        for done, path in enumerate(files, 1):
            results = pending.popleft().result()
            next_index = done+args.workers-1
            if next_index < len(files):
                pending.append(pool.submit(scan, files[next_index]))
            selected = []
            for row, count in results:
                name = row[0]
                if name in seen:
                    raise ValueError(f'Duplicate ligand: {name}')
                seen.add(name);distribution[count] += 1
                if count >= args.min_heteroatoms:
                    retained[name] = count;selected.append(row)
                else:
                    excluded += 1;rejected.writerow([name,count,path.stem])
            with (staging/'manifests'/path.name).open('w', newline='') as handle:
                csv.writer(handle).writerows(selected)
            counts.append(len(selected))
            if done == 1 or done%100 == 0 or done == len(files):
                audit.flush()
                print(f'Batches {done}/{len(files)}; checked {len(seen)}; retained {len(retained)}; '
                      f'excluded {excluded}; elapsed {time.monotonic()-started:.1f}s', flush=True)
    source_names = set()
    with source.open(newline='') as original, (staging/'ligands.csv').open('w', newline='') as final:
        reader = csv.DictReader(original)
        columns = list(reader.fieldnames)
        if 'heteroatom_count' not in columns:columns.append('heteroatom_count')
        writer = csv.DictWriter(final, fieldnames=columns);writer.writeheader()
        for row in reader:
            name = row['ligand']
            ratio = float(row['real_motif_ratio'])
            if not math.isfinite(ratio) or ratio <= args.min_motif_ratio:
                raise ValueError('Source includes a ligand failing the motif-ratio threshold')
            if name in source_names:
                raise ValueError('Duplicate source row')
            source_names.add(name)
            if name in retained:
                writer.writerow(dict(row, heteroatom_count=retained[name]))
    if source_names != seen:
        raise ValueError('Input list and per-batch manifests differ')
    report = dict(input_ligands=len(seen),ligands=len(retained),excluded_ligands=excluded,
        batches=len(files),min_heteroatoms=args.min_heteroatoms,
        heteroatom_definition='physical atoms other than carbon and hydrogen; includes halogens',
        min_motif_ratio_exclusive=args.min_motif_ratio,workers=args.workers,
        input_list=str(output/'ligands.csv'),input_manifests=str(output/'manifests'),
        minimum_per_batch=min(counts),maximum_per_batch=max(counts),
        heteroatom_count_distribution=dict(sorted(distribution.items())),
        source_signature=signature,elapsed_seconds=time.monotonic()-started)
    (staging/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
    staging.replace(output)
    print(json.dumps(report,indent=2),flush=True)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('run-dir','inputs-dir','output-dir','checkpoint-dir','atom-properties'):
        parser.add_argument('--'+name, required=True)
    parser.add_argument('--min-heteroatoms',type=int,default=4)
    parser.add_argument('--min-motif-ratio',type=float,default=.25)
    parser.add_argument('--workers',type=int,default=6)
    args = parser.parse_args()
    if args.workers < 1 or args.min_heteroatoms < 0:
        parser.error('workers must be positive and min-heteroatoms nonnegative')
    os.umask(0o027)
    build(args)


if __name__ == '__main__':
    main()
