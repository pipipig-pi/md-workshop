import json
import sys
from collections import defaultdict

from pymol.querying import cif_get_array
from pymol2 import PyMOL


def cif_rows(cmd, *fields):
    columns = [cif_get_array("structure", field, _self=cmd) or () for field in fields]
    return zip(*columns, strict=True) if columns and len({len(column) for column in columns}) == 1 else ()


def protein_sequence_gaps(cmd):
    """Compare the declared sequence with coordinates by label asym/sequence ID."""
    expected = defaultdict(dict)
    for chain, position, name in cif_rows(cmd, "_pdbx_poly_seq_scheme.asym_id",
                                          "_pdbx_poly_seq_scheme.seq_id", "_pdbx_poly_seq_scheme.mon_id"):
        if chain and (position or '').isdigit() and name:
            expected[chain][position] = name
    if not expected:
        sequences = defaultdict(dict)
        for entity, position, name in cif_rows(cmd, "_entity_poly_seq.entity_id", "_entity_poly_seq.num",
                                               "_entity_poly_seq.mon_id"):
            if entity and (position or '').isdigit() and name:
                sequences[entity][position] = name
        for chain, entity in cif_rows(cmd, "_struct_asym.id", "_struct_asym.entity_id"):
            if chain and entity in sequences:
                expected[chain] = sequences[entity]

    observed = defaultdict(set)
    for chain, position in cif_rows(cmd, "_atom_site.label_asym_id", "_atom_site.label_seq_id"):
        if chain and position:
            observed[chain].add(position)
    gaps = {}
    for chain, sequence in expected.items():
        present = [int(position) for position in observed[chain] if (position or '').isdigit()]
        if present:
            first, last = min(present), max(present)
            gaps[chain] = [(position, name, "N 端" if int(position) < first else "C 端" if int(position) > last else "链内",
                            "CIF 声明序列（序列位置）")
                           for position, name in sorted(sequence.items(), key=lambda row: int(row[0]))
                           if position not in observed[chain]]
    return gaps


def covalently_linked_sites(cmd):
    def column(key):
        return cif_get_array("structure", "_struct_conn." + key, _self=cmd) or ()

    kinds = column("conn_type_id")
    linked = set()
    for index in (1, 2):
        for scope in ("auth", "label"):
            fields = [column(f"ptnr{index}_{scope}_{key}_id") for key in ("asym", "seq", "comp")]
            for kind, chain, residue, name in zip(kinds, *fields):
                if kind and kind.casefold().startswith(("covale", "disulf", "modres")):
                    linked.add((chain, residue, name))
    return linked


def read_cif(path):
    with PyMOL() as viewer:
        cmd = viewer.cmd
        cmd.set("cif_keepinmemory", 1)
        cmd.load(path, "structure", format="cif", quiet=1)
        if cmd.count_states("structure") != 1:
            raise ValueError("请选择单模型 AF3 CIF。")
        chains, ligands = defaultdict(list), defaultdict(list)
        for atom in cmd.get_model("structure and polymer.protein", state=1).atom:
            chains[(atom.segi, atom.chain)].append(atom)
        for atom in cmd.get_model("structure and not polymer and not solvent", state=1).atom:
            ligands[(atom.segi, atom.chain, atom.resi, atom.resn)].append(atom)
        protein_indices = {atom.index for atoms in chains.values() for atom in atoms}
        model = cmd.get_model("structure", state=1)
        attached = set()
        for bond in model.bond:
            left, right = (model.atom[i].index for i in bond.index)
            if (left in protein_indices) != (right in protein_indices):
                attached.add(right if left in protein_indices else left)

        def pdb(atoms):
            cmd.select_list("export_atoms", "structure", [atom.index for atom in atoms], mode="index", quiet=1)
            return cmd.get_pdbstr("export_atoms", state=1)

        linked = covalently_linked_sites(cmd)
        gaps = protein_sequence_gaps(cmd)
        ions = []
        for (segment, chain, residue, name), atoms in ligands.items():
            if len(atoms) == 1:
                ions.append({"name": name, "chain": chain or segment, "residue": residue, "pdb": pdb(atoms),
                             "element": atoms[0].symbol, "segment": segment,
                             "linked": bool({(chain, residue, name), (segment, residue, name)} & linked)})

        return {
            "chains": [{"name": chain or segment or "未标记", "segment": segment, "pdb": pdb(atoms),
                        "first": atoms[0].resi, "last": atoms[-1].resi,
                        "residues": len({atom.resi for atom in atoms}), "atoms": len(atoms),
                        "sequence_gaps": gaps.get(segment or chain)}
                       for (segment, chain), atoms in chains.items()],
            "ligands": [{"name": name, "chain": chain or segment, "residue": residue, "pdb": pdb(atoms),
                         "atoms": len(atoms)}
                        for (segment, chain, residue, name), atoms in ligands.items()
                        if not any(atom.index in attached for atom in atoms)
                        and sum(atom.symbol.upper() != "H" for atom in atoms) > 1],
            "ions": ions,
        }


if __name__ == "__main__":
    try:
        print(json.dumps(read_cif(sys.argv[1])))
    except Exception as error:
        print(json.dumps({"error": str(error)}))
        sys.exit(1)
