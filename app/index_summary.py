"""Rows for the index summary shown in the trajectory analysis panel."""

from collections import Counter
from functools import lru_cache
import re

from receptor_ions import STRUCTURAL_ION_GROUP
from trajectory_analysis import COMPLEX_SCOPES, LEGACY_CHAIN_GROUPS


SCOPES = {**COMPLEX_SCOPES,
          "ions": ("结构离子", STRUCTURAL_ION_GROUP),
          "solvent": ("水与游离离子", "SOLV"),
          "system": ("全体系", "System")}
ORDER = ("a", "b", "c", "ab", "protein", "ions", "ligand", "complex", "solvent", "system")
CHARGES = str.maketrans("0123456789+-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻")


def file_details(path, reader, fallback):
    if path:
        try:
            info = path.stat()
            return reader(path, info.st_size, info.st_mtime_ns)
        except OSError:
            pass
    return fallback


@lru_cache(maxsize=8)
def index_names(path, size, modified):
    return frozenset(name.decode("ascii") for name in
                     re.findall(rb"(?m)^[ \t]*\[[ \t]*([A-Za-z0-9_]+)[ \t]*\]", path.read_bytes()))


def ion_components(ions, count):
    species = Counter((ion.get("element") or ion.get("name"), ion.get("charge_e")) for ion in ions)
    if sum(species.values()) != count or any(not element for element, _ in species):
        return f"{count:,} 颗结构离子"
    parts = []
    for (element, charge), total in species.items():
        suffix = (f"{abs(charge) if abs(charge) != 1 else ''}{'+' if charge > 0 else '-'}".translate(CHARGES)
                  if charge else "")
        parts.append(f"{total:,} 颗 {element}{suffix}")
    return " ＋ ".join(parts)


def span(first, last, *, commas=False):
    if commas:
        return f"{first:,}" if first == last else f"{first:,}–{last:,}"
    return str(first) if first == last else f"{first}–{last}"


def topology_labels(values):
    first, last = values.get("residue_first"), values.get("residue_last")
    if first is None:
        return ""
    labels = f"{first}、{last}" if last == first + 1 else span(first, last)
    return f"，拓扑残基号 {labels}"


def group_name(canonical, names, *, manual=False):
    aliases = [old for old, new in LEGACY_CHAIN_GROUPS.items() if new == canonical]
    if manual:
        for name in (canonical, *aliases):
            group = f"Analysis_{name}"
            if group in names:
                return group
    if canonical not in names:
        for alias in aliases:
            if alias in names:
                return f"{canonical}（{alias}）"
    return canonical


def index_rows(saved, *, index=None, ions=()):
    names = file_details(index, index_names, frozenset())
    groups = {}
    for scope, (_, canonical) in SCOPES.items():
        # Use analysis selection summaries for chains and ligand, and the full SOLU summary for composition.
        keys = (scope, canonical) if scope in {"a", "b", "c", "ab", "ligand"} else (canonical, scope)
        keys += tuple(old for old, new in LEGACY_CHAIN_GROUPS.items() if new == canonical)
        for key in keys:
            if key in saved:
                groups[scope] = saved[key]
                break

    if "system" not in groups and "complex" in groups and "solvent" in groups:
        solute, solvent = groups["complex"], groups["solvent"]
        groups["system"] = {"atoms": solute["atoms"] + solvent["atoms"], "atom_range": True,
                            "first": min(solute["first"], solvent["first"]),
                            "last": max(solute["last"], solvent["last"])}

    ion_count = groups.get("ions", {}).get("atoms", 0)
    ion_text = ion_components(ions, ion_count) if ion_count else ""
    protein_count = groups.get("protein", {}).get("residues", 0)
    for scope in ORDER:
        if scope not in groups:
            continue
        values = groups[scope]
        label, canonical = SCOPES[scope]
        first, last = values["first"], values["last"]
        atoms, residues = values["atoms"], values.get("residues", 0)
        atom_range = "—"
        if values.get("atom_range"):
            atom_range = span(first, last, commas=True)
            if atoms < last - first + 1:
                atom_range += "（非连续）"
        if scope in {"a", "b", "c"}:
            residue_span = span(values["residue_first"], values["residue_last"]) if "residue_first" in values else (
                "" if values.get("atom_range") else span(first, last))
            composition = f"链内残基 {residue_span}，共 {residues:,} 个" if residue_span else f"{residues:,} 个蛋白残基"
        elif scope == "ab":
            chain_a = groups.get("a", {}).get("residues", 0)
            chain_b = groups.get("b", {}).get("residues", 0)
            composition = f"{residues:,} 个蛋白残基"
            if chain_a and chain_b and residues == chain_a + chain_b:
                composition = f"A 链 {chain_a:,} ＋ B 链 {chain_b:,}，共 {composition}"
        elif scope == "protein":
            composition = f"{residues:,} 个蛋白残基，仅含蛋白"
        elif scope == "ions":
            composition = ion_text + topology_labels(values)
        elif scope == "ligand":
            composition = "1 个配体" + topology_labels(values)
        elif scope == "complex":
            parts = [f"{protein_count:,} 个蛋白残基" if protein_count else "蛋白"]
            if "ligand" in groups:
                parts.append("1 个配体")
            composition = " ＋ ".join(filter(None, (*parts, ion_text)))
        elif scope == "solvent":
            composition = "水、游离 Na⁺ 和 Cl⁻" if {"NA", "CL"} <= names else "水与游离盐离子"
        else:
            composition = "完整复合体 ＋ 水与游离离子"
        yield (label, atom_range, composition, f"{atoms:,}",
               group_name(canonical, names, manual=scope in {"a", "b", "c", "ab", "ligand"}))
