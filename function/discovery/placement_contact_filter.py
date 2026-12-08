"""Chemical typing and pose geometry for required receptor-ligand contacts."""
from functools import lru_cache
import json
import math
from pathlib import Path
import sys
import tarfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'utils'))
from check_hbonds_in_placements import parse_pdb, distance, angle_deg

CONTACT_COLUMNS = ['required_hbond_count', 'required_hbond_residue',
                   'required_hbond_atom', 'required_hbond_geometry']


@lru_cache(maxsize=256)
def parameter_atoms(path):
    types, bonds, residue = {}, {}, None
    for line in Path(path).read_text().splitlines():
        fields = line.split()
        if not fields:
            continue
        if fields[0] == 'IO_STRING':
            residue = fields[1]
        elif fields[0] == 'ATOM':
            types[fields[1]] = fields[2]
        elif fields[0] in ('BOND', 'BOND_TYPE'):
            a, b = fields[1:3]
            bonds.setdefault(a, set()).add(b)
            bonds.setdefault(b, set()).add(a)
    if not types or not residue:
        raise ValueError(f'Invalid ligand parameter file: {path}')
    return types, bonds, residue


def contact_geometry(atoms, metadata, params_path, config):
    """Require the specified significant motif and at least one typed H-bond."""
    threshold = config.get('min_real_motif_ratio')
    if threshold is not None:
        ratio = metadata.get('real_motif_ratio')
        if ratio is None or not math.isfinite(float(ratio)):
            raise ValueError('Placement lacks a finite real-motif ratio')
        if float(ratio) <= threshold:
            return []
    index = str(config['pose_residue'])
    if index not in metadata.get('significant_residues', []):
        return []
    protein = [a for a in atoms if a.chain == config['protein_chain'] and
               a.resseq == index and a.resname == config['resname']]
    site = next((a for a in protein if a.name == config['atom']), None)
    if site is None:
        return []
    types, bonds, residue = parameter_atoms(str(params_path))
    ligand = [a for a in atoms if a.chain == config['ligand_chain'] and a.resname == residue]
    if not ligand or len({a.residue_key for a in ligand}) != 1:
        raise ValueError('Expected exactly one parameter-matched ligand residue')
    lig = {a.name:a for a in ligand}
    if len(lig) != len(ligand) or any(a.name not in types for a in ligand):
        raise ValueError('Ligand atom names do not match its parameter file')
    properties = config['atom_types']
    for atom in ligand:
        if types[atom.name] not in properties:
            raise ValueError(f'Unknown Rosetta atom type: {types[atom.name]}')
    hits = []
    def check(donor, hydrogen, acceptor, direction):
        da, ha = distance(donor, acceptor), distance(hydrogen, acceptor)
        angle = angle_deg(donor, hydrogen, acceptor)
        if da <= config['max_da'] and ha <= config['max_ha'] and angle >= config['min_angle']:
            hits.append(dict(direction=direction, donor_atom=donor.name,
                             hydrogen_atom=hydrogen.name, acceptor_atom=acceptor.name,
                             d_DA=round(da, 6), d_HA=round(ha, 6), angle_DHA=round(angle, 6)))
    # Tyr OH can donate through its bonded hydrogen or accept from a typed
    # ligand donor. Protonated nitrogens are not treated as acceptors.
    for hydrogen in protein:
        if hydrogen.element == 'H' and distance(site, hydrogen) <= 1.4:
            for acceptor in ligand:
                if 'ACCEPTOR' in properties[types[acceptor.name]]:
                    check(site, hydrogen, acceptor, 'protein_donor')
    for donor in ligand:
        if 'DONOR' not in properties[types[donor.name]]:
            continue
        for name in bonds.get(donor.name, ()):
            hydrogen = lig.get(name)
            if hydrogen is not None and hydrogen.element == 'H' and distance(donor, hydrogen) <= 1.4:
                check(donor, hydrogen, site, 'ligand_donor')
    return hits


def filter_scores(work, results, params_dir, config):
    """Filter both CSVs before best-pose selection; retain contact evidence."""
    expected = {Path(row['file']).name for row in results['weighted_scores.csv'][1]}
    raw_names = {Path(row['file']).name for row in results['raw_scores.csv'][1]}
    if expected != raw_names:
        raise ValueError('Raw and weighted placement sets differ')
    total = len(expected)
    if config.get('max_ddg') is not None:
        threshold = float(config['max_ddg'])
        if not math.isfinite(threshold):
            raise ValueError('DDG threshold must be finite')
        passing = set()
        for row in results['raw_scores.csv'][1]:
            try:
                ddg = float(row.get('ddg', ''))
            except (TypeError, ValueError):
                continue
            if math.isfinite(ddg) and ddg <= threshold:
                passing.add(Path(row['file']).name)
        expected &= passing
    evidence, checked = {}, set()
    temporary = work/'.contact_check.pdb'
    try:
        if expected:
            with tarfile.open(work/'placements.tar.gz') as archive:
                for member in archive:
                    name = Path(member.name).name
                    if not member.isfile() or name not in expected:
                        continue
                    if name in checked:
                        raise ValueError(f'Duplicate placement archive member: {name}')
                    checked.add(name)
                    with archive.extractfile(member) as handle:
                        temporary.write_bytes(handle.read())
                    atoms, metadata = parse_pdb(temporary)
                    ligand_name = metadata.get('ligand_name', '')
                    if not ligand_name or Path(ligand_name).name != ligand_name:
                        raise ValueError(f'Invalid placement ligand name: {name}')
                    params = params_dir/(ligand_name+'.params')
                    hits = contact_geometry(atoms, metadata, params, config)
                    if hits:
                        evidence[name] = dict(required_hbond_count=str(len(hits)),
                            required_hbond_residue=config['label'], required_hbond_atom=config['atom'],
                            required_hbond_geometry=json.dumps(hits, separators=(',', ':')))
        if checked != expected:
            raise ValueError(f'Missing scored placement coordinates: {sorted(expected-checked)[:10]}')
    finally:
        temporary.unlink(missing_ok=True)
    for name in ('weighted_scores.csv', 'raw_scores.csv'):
        fields, rows = results[name]
        results[name] = [fields+[c for c in CONTACT_COLUMNS if c not in fields],
                        [{**row, **evidence[Path(row['file']).name]} for row in rows
                         if Path(row['file']).name in evidence]]
    print(f"Required contact {config['label']}:{config['atom']}: {len(evidence)}/{total} placements pass DDG, motif and geometry", flush=True)
