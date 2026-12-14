import os, sys, argparse, copy, tempfile, shutil, re
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from subprocess import Popen, PIPE

from utils import (
    compute_score_and_clashes,
    get_features,
    multidock,
    res2surf,
    select_patches,
    set_params,
    surf2atom,
    transform_structure,
)


def read_protein_ids(path):
    with open(path, 'r') as handle:
        return [
            line.strip()
            for line in handle
            if line.strip() and not line.lstrip().startswith('#')
        ]


def create_parser():
    p = argparse.ArgumentParser(
        description='MaSIF-mimicry screen of one prepared database against another.'
    )

    # Interface (seed) database: the patches to search against.
    p.add_argument('--seed_db_root', type=str, required=True,
                   help='Root containing data/<seed_db> for the interface database')
    p.add_argument('--seed_db', type=str, required=True,
                   help='Name of the interface database')
    seed_group = p.add_mutually_exclusive_group(required=True)
    seed_group.add_argument('--seed_pdb', type=str,
                            help='Single interface PDB identifier (PDB_X or PDB_X_X)')
    seed_group.add_argument('--split_seed_list', type=str,
                            help='File containing one interface PDB identifier per line')

    # Query (target) database: the proteins whose surfaces are screened.
    p.add_argument('--target_db_root', type=str, required=True,
                   help='Root containing data/<target_db> for the query database')
    p.add_argument('--target_db', type=str, required=True,
                   help='Name of the query database')
    target_group = p.add_mutually_exclusive_group(required=True)
    target_group.add_argument('--target_pdb', type=str,
                              help='Single query PDB identifier (PDB_X or PDB_X_X)')
    target_group.add_argument('--target_list', type=str,
                              help='File containing one query PDB identifier per line')
    p.add_argument('--target_ppi_id', choices=['p1', 'p2'], default='p1',
                   help='Chain side of a two-chain query to screen')
    p.add_argument('--target_chain', type=str,
                   help='Query chain used with --target_residue/--target_atom')
    p.add_argument('--target_residue', type=int,
                   help='Query residue used to focus the query patches')
    p.add_argument('--target_atom', type=str,
                   help='Query atom used with --target_residue')

    # Selection and alignment thresholds.
    p.add_argument('--num_points', type=int, default=5,
                   help='Number of nearest points for a focused query')
    p.add_argument('--downsample', type=int, default=5,
                   help='Downsampling rate used to reduce overlapping patch centers')
    p.add_argument('--top_iface_percent', type=float, default=0.0,
                   help='Fraction of top interface-scoring patches to retain (0.005 = 0.5%%)')
    p.add_argument('--iface_cutoff', type=float, default=0.0,
                   help='Minimum interface-propensity score for patch centers')
    p.add_argument('--interface_only', action='store_true',
                   help='Restrict interface-database patches to known interface vertices')
    p.add_argument('--desc_dist_cutoff', type=float, default=1.5,
                   help='Descriptor-distance cutoff used before alignment')
    p.add_argument('--desc_dist_score_cutoff', type=float, default=0.25,
                   help='Minimum post-alignment mimicry score')

    # Output and scoring.
    p.add_argument('--output_dir', type=str, default='.',
                   help='Output directory')
    p.add_argument('--output_postfix', type=str, default='outputs',
                   help='Subdirectory used when --flat_output is not set')
    p.add_argument('--flat_output', action='store_true',
                   help='Write interface-database folders directly below output_dir')
    p.add_argument('--count_clashes', action='store_true',
                   help='Compute clashes between the transformed interface and query')
    p.add_argument('--ca_clash_threshold', type=float, default=100.0,
                   help='Maximum allowed CA clashes')
    p.add_argument('--heavy_atom_clash_threshold', type=float, default=100.0,
                   help='Maximum allowed heavy-atom clashes')
    p.add_argument('--usalign_bin', type=str,
                   default=os.environ.get('USALIGN_BIN', '/install/USalign/USalign'),
                   help='Path to the USalign executable')
    return p


def select_query_patches(feats, pdb_id, args):
    if args.target_residue is not None and args.target_atom is not None:
        expected_chain = target_chain(pdb_id, args.target_ppi_id)
        if args.target_chain is None or args.target_chain != expected_chain:
            raise ValueError(
                'Target chain %s does not match query %s chain %s'
                % (args.target_chain, pdb_id, expected_chain)
            )
        iface = feats['iface'][0]
        nearest = res2surf(
            np.array(feats['mesh'].vertices),
            feats['pdb'],
            chain=args.target_chain,
            residue=args.target_residue,
            atom_name=args.target_atom,
            k=10,
        )
        nearest_idx = nearest[0]
        selected = nearest_idx[iface[nearest_idx].argsort()[::-1][:args.num_points]]
        return selected, feats['desc'][selected]
    selected, descs, _ = select_patches(
        feats,
        downsample_rate=args.downsample,
        iface_cutoff=args.iface_cutoff,
        top_iface_percent=args.top_iface_percent,
        interface_only=False,
        verbose=False,
    )
    return selected, descs


def ppi_roles(pdb_id):
    parts = pdb_id.split('_')
    if len(parts) == 2:
        return ['p1']
    if len(parts) == 3:
        return ['p1', 'p2']
    raise ValueError('Invalid PDB identifier %s; use PDB_X or PDB_X_X' % pdb_id)


def target_chain(pdb_id, ppi_id):
    parts = pdb_id.split('_')
    if len(parts) == 2:
        if ppi_id == 'p1':
            return parts[1]
        raise ValueError('Query %s has no %s chain' % (pdb_id, ppi_id))
    if len(parts) < 3:
        raise ValueError('Query %s has no %s chain' % (pdb_id, ppi_id))
    return parts[1] if ppi_id == 'p1' else parts[2]


def usalign_scores(usalign_bin, source_pdb, target_pdb):
    if not os.path.isfile(usalign_bin):
        return 0.0, 0.0
    process = Popen(
        [usalign_bin, source_pdb, target_pdb, '-mm', '0', '-ter', '2'],
        stdout=PIPE,
        stderr=PIPE,
    )
    stdout, _ = process.communicate()
    values = []
    for line in stdout.decode().splitlines():
        if 'TM-score=' in line:
            match = re.search(r'TM-score=\s*([0-9.]+)', line)
            if match:
                values.append(float(match.group(1)))
    return (values[0] if values else 0.0, values[1] if len(values) > 1 else 0.0)


def result_columns(count_clashes):
    columns = {
        'P1_id': [],
        'P2_id': [],
        'P1_source_ppi_id': [],
        'P2_source_ppi_id': [],
        'P1_source_residue': [],
        'P2_source_residue': [],
        'P1_source_site': [],
        'P2_source_site': [],
        'P1_source_TMscore': [],
        'P2_source_TMscore': [],
        'P1_source_iface': [],
        'P2_source_iface': [],
        'MaSIF-score': [],
    }
    if count_clashes:
        columns['ca_clash'] = []
        columns['heavy_atom_clash'] = []
    return columns


def main(args):
    if args.target_pdb:
        query_ids = [args.target_pdb]
    else:
        query_ids = read_protein_ids(args.target_list)
    if args.seed_pdb:
        seed_ids = [args.seed_pdb]
    else:
        seed_ids = read_protein_ids(args.split_seed_list)
    if not query_ids or not seed_ids:
        print('Empty query or interface identifier list.', file=sys.stderr)
        return 1

    params = set_params(
        target_root=os.path.join(args.target_db_root, 'data', args.target_db),
        masif_db_root=args.seed_db_root,
        db_name=args.seed_db,
    )
    local_tmp_dir = os.getenv('TMPDIR', tempfile.gettempdir())
    os.makedirs(local_tmp_dir, exist_ok=True)

    if args.flat_output:
        result_root = args.output_dir
    else:
        result_root = os.path.join(args.output_dir, args.output_postfix)
    os.makedirs(result_root, exist_ok=True)

    print('Searching %d query protein(s) against %d interface protein(s).' % (
        len(query_ids), len(seed_ids)
    ))

    screened_queries = 0
    for query_id in query_ids:
        try:
            query_feats = get_features(
                params, query_id, args.target_ppi_id, source=False, flip_desc=False
            )
            query_sites, query_descs = select_query_patches(
                query_feats, query_id, args
            )
        except Exception as exc:
            print('Skipping query %s: %s' % (query_id, exc), file=sys.stderr)
            continue
        if len(query_sites) == 0:
            print('No patches selected for query %s; skipping.' % query_id)
            continue

        query_chain = None
        query_raw_pdb = None
        count_clashes = args.count_clashes
        if count_clashes:
            try:
                query_chain = target_chain(query_id, args.target_ppi_id)
            except ValueError as exc:
                print('Skipping query %s: %s' % (query_id, exc), file=sys.stderr)
                continue
            query_raw_pdb = os.path.join(
                params['masif_target_root'],
                'data_preparation',
                '00-raw_pdbs',
                '%s.pdb' % query_id.split('_')[0],
            )
            if not os.path.exists(query_raw_pdb):
                print(
                    'Skipping query %s: raw PDB for clash counting is missing at %s'
                    % (query_id, query_raw_pdb),
                    file=sys.stderr,
                )
                continue

        if not args.flat_output:
            query_dir = os.path.join(result_root, query_id)
            os.makedirs(query_dir, exist_ok=True)
            shutil.copy(query_feats['pdb'], os.path.join(query_dir, '%s.pdb' % query_id))

        query_residues = {}
        screened_queries += 1
        print('Query %s: %d patch center(s).' % (query_id, len(query_sites)))

        for seed_id in seed_ids:
            try:
                seed_roles = ppi_roles(seed_id)
            except ValueError as exc:
                print('Skipping interface %s: %s' % (seed_id, exc), file=sys.stderr)
                continue
            for seed_ppi_id in seed_roles:
                try:
                    seed_feats = get_features(
                        params, seed_id, seed_ppi_id, source=True, flip_desc=False
                    )
                    seed_sites, seed_descs, _ = select_patches(
                        seed_feats,
                        downsample_rate=args.downsample,
                        iface_cutoff=args.iface_cutoff,
                        top_iface_percent=args.top_iface_percent,
                        interface_only=args.interface_only,
                        verbose=False,
                    )
                    if len(seed_sites) == 0:
                        continue

                    desc_dist = cdist(seed_descs, query_descs)
                    if np.min(desc_dist) >= args.desc_dist_cutoff:
                        continue

                    if args.flat_output:
                        output_root = os.path.join(result_root, seed_id)
                    else:
                        output_root = os.path.join(result_root, query_id, seed_id)
                    columns = result_columns(count_clashes)

                    for query_index, query_site in enumerate(query_sites):
                        candidate_indices = np.where(
                            desc_dist[:, query_index] < args.desc_dist_cutoff
                        )[0]
                        if len(candidate_indices) == 0:
                            continue
                        source_sites = seed_sites[candidate_indices]

                        all_results, _, _, _ = multidock(
                            source_pt=source_sites,
                            source_pcd=seed_feats['pcd'],
                            source_patch_idxs=seed_feats['indices'],
                            source_descs=seed_feats['desc'],
                            target_pt=query_site,
                            target_pcd=query_feats['pcd'],
                            target_patch_idxs=query_feats['indices'],
                            target_descs=query_feats['desc'],
                            binder_align=False,
                        )

                        for result, source_site in zip(all_results, source_sites):
                            out_filename_base = '%s_%s_%s_to_%s_%s_%s' % (
                                seed_id,
                                seed_ppi_id,
                                source_site,
                                query_id,
                                args.target_ppi_id,
                                query_site,
                            )
                            seed_pcd = copy.deepcopy(seed_feats['pcd'])
                            seed_pcd.transform(result.transformation)
                            pose_path = os.path.join(
                                local_tmp_dir, '%s.pdb' % out_filename_base
                            )
                            transform_structure(
                                seed_feats['pdb'], result.transformation, pose_path
                            )

                            if count_clashes:
                                score, _ = compute_score_and_clashes(
                                    P1_pdb=pose_path,
                                    P1_pcd=seed_pcd,
                                    P1_descs=seed_feats['desc'],
                                    P1_site=source_site,
                                    P1_indices=seed_feats['indices'],
                                    P2_pdb=query_feats['pdb'],
                                    P2_pcd=query_feats['pcd'],
                                    P2_descs=query_feats['desc'],
                                    P2_site=query_site,
                                    P2_indices=query_feats['indices'],
                                    compute_clashes=True,
                                    target_structure=query_raw_pdb,
                                    target_chain=query_chain,
                                    ca_clash_threshold=args.ca_clash_threshold,
                                    heavy_atom_clash_threshold=args.heavy_atom_clash_threshold,
                                )
                            else:
                                score, _ = compute_score_and_clashes(
                                    P1_pdb=pose_path,
                                    P1_pcd=seed_pcd,
                                    P1_descs=seed_feats['desc'],
                                    P1_site=source_site,
                                    P1_indices=seed_feats['indices'],
                                    P2_pdb=query_feats['pdb'],
                                    P2_pcd=query_feats['pcd'],
                                    P2_descs=query_feats['desc'],
                                    P2_site=query_site,
                                    P2_indices=query_feats['indices'],
                                    compute_clashes=False,
                                )

                            score_ok = score[1] >= args.desc_dist_score_cutoff
                            if count_clashes:
                                score_ok = score_ok and (
                                    score[0][0] <= args.ca_clash_threshold
                                    and score[0][1] <= args.heavy_atom_clash_threshold
                                )
                            if not score_ok:
                                try:
                                    os.remove(pose_path)
                                except OSError:
                                    pass
                                continue

                            os.makedirs(output_root, exist_ok=True)
                            shutil.copy(
                                query_feats['pdb'],
                                os.path.join(output_root, '%s.pdb' % query_id),
                            )
                            shutil.move(
                                pose_path,
                                os.path.join(output_root, '%s.pdb' % out_filename_base),
                            )

                            seed_nearest_atom, _ = surf2atom(
                                point_coords=np.array(seed_pcd.points)[source_site].reshape(1, -1),
                                pdb_path=os.path.join(
                                    output_root, '%s.pdb' % out_filename_base
                                ),
                            )
                            seed_residue = seed_nearest_atom[0].get_parent().get_id()[1]

                            if query_site not in query_residues:
                                query_nearest_atom, _ = surf2atom(
                                    point_coords=np.array(query_feats['pcd'].points)[query_site].reshape(1, -1),
                                    pdb_path=query_feats['pdb'],
                                )
                                query_residues[query_site] = (
                                    query_nearest_atom[0].get_parent().get_id()[1]
                                )
                            query_residue = query_residues[query_site]

                            tmscore_seed, tmscore_query = usalign_scores(
                                args.usalign_bin,
                                seed_feats['pdb'],
                                query_feats['pdb'],
                            )

                            columns['P1_id'].append(seed_id)
                            columns['P2_id'].append(query_id)
                            columns['P1_source_ppi_id'].append(seed_ppi_id)
                            columns['P2_source_ppi_id'].append(args.target_ppi_id)
                            columns['P1_source_residue'].append(seed_residue)
                            columns['P2_source_residue'].append(query_residue)
                            columns['P1_source_site'].append(int(source_site))
                            columns['P2_source_site'].append(int(query_site))
                            columns['P1_source_TMscore'].append(tmscore_seed)
                            columns['P2_source_TMscore'].append(tmscore_query)
                            columns['P1_source_iface'].append(
                                seed_feats['iface'][0][source_site]
                            )
                            columns['P2_source_iface'].append(
                                query_feats['iface'][0][query_site]
                            )
                            columns['MaSIF-score'].append(score[1])
                            if count_clashes:
                                columns['ca_clash'].append(score[0][0])
                                columns['heavy_atom_clash'].append(score[0][1])

                    if len(columns['P1_id']) > 0:
                        if args.flat_output:
                            os.makedirs(output_root, exist_ok=True)
                        csv_path = os.path.join(
                            output_root,
                            '%s_%s_to_%s_%s.csv' % (
                                seed_id,
                                seed_ppi_id,
                                query_id,
                                args.target_ppi_id,
                            ),
                        )
                        pd.DataFrame(columns).to_csv(csv_path, index=False)
                except Exception as exc:
                    print(
                        'Skipping alignment %s %s -> %s: %s'
                        % (seed_id, seed_ppi_id, query_id, exc),
                        file=sys.stderr,
                    )
                    continue

    if screened_queries == 0:
        print('No query protein could be screened.', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    parser = create_parser()
    args = parser.parse_args()
    sys.exit(main(args))
