"""标签与分子式的回归测试（0.3.6）。

两处都是"SMARTS 写宽了/写窄了"的典型：

1. ``labels.toml`` 的 ``-COO-`` 用的是 ``[CX3](=[OX1])[OX2;H0]``，这匹配
   **所有酯、酸酐、内酯**——乙酸乙酯的羰基碳被标成羧酸根。而真正的羧酸根
   阴离子（氧是 ``[OX1-]``，不是 ``[OX2;H0]``）反倒匹配不上，乙酸钠被标成
   ``C=O``、甲酸钠被标成 ``-CHO``。两边同时错。

2. ``ms/formula.py`` 里有个 ``_known_symbols()`` 从来没被调用过（真正用的是
   模块级常量 ``_KNOWN_SYMBOLS``），docstring 还写着"调用前需确保已 AddHs"，
   而实现里已经用 ``GetTotalNumHs()`` 把隐式氢补上了。
"""

from __future__ import annotations

from rdkit import Chem

from nmrflow.mol.prepare import prepare
from nmrflow.ms.formula import formula_from_mol
from nmrflow.report.label import label_for_13c


def _carbonyl_idx(mol) -> int:
    for atom in mol.GetAtoms():
        if atom.GetSymbol() != "C":
            continue
        for bond in atom.GetBonds():
            if bond.GetBondType() == Chem.BondType.DOUBLE and bond.GetOtherAtom(atom).GetSymbol() == "O":
                return atom.GetIdx()
    raise AssertionError("找不到羰基碳")


# ---------------------------------------------------------------------------
# ¹³C 归属标签
# ---------------------------------------------------------------------------
def test_carboxylate_anion_is_labelled_coo():
    """乙酸钠、甲酸钠的羧基碳要标成 -COO-。"""
    for smiles, label in [
        ("CC(=O)[O-].[Na+]", "乙酸钠"),
        ("O=C[O-].[Na+]", "甲酸钠"),
        ("[O-]C(=O)c1ccccc1.[Na+]", "苯甲酸钠"),
    ]:
        prep = prepare(smiles)
        idx = _carbonyl_idx(prep.heavy)
        assert label_for_13c(prep.heavy, idx) == "-COO-", f"{label} 的标签不对"


def test_ester_is_not_labelled_as_carboxylate():
    """酯、酸酐、内酯的羰基碳不是羧酸根——原来全被标成 -COO-。"""
    for smiles, label in [
        ("CCOC(=O)C", "乙酸乙酯"),
        ("COC(=O)c1ccccc1", "苯甲酸甲酯"),
        ("O=C1CCCO1", "γ-丁内酯"),
        ("CC(=O)OC(C)=O", "乙酸酐"),
    ]:
        prep = prepare(smiles)
        idx = _carbonyl_idx(prep.heavy)
        assert label_for_13c(prep.heavy, idx) != "-COO-", f"{label} 被误标成羧酸根"


def test_neutral_carboxylic_acid_still_labelled_cooh():
    """中性羧酸不受影响。"""
    for smiles, label in [
        ("CC(=O)O", "乙酸"),
        ("O=C(O)c1ccccc1", "苯甲酸"),
        ("O=CO", "甲酸"),
    ]:
        prep = prepare(smiles)
        idx = _carbonyl_idx(prep.heavy)
        assert label_for_13c(prep.heavy, idx) == "-COOH", f"{label} 的标签不对"


def test_amide_still_labelled_conh():
    """酰胺不该被羧酸根规则捞走。"""
    prep = prepare("CC(=O)N")
    assert label_for_13c(prep.heavy, _carbonyl_idx(prep.heavy)) == "-CONH-"


# ---------------------------------------------------------------------------
# 分子式
# ---------------------------------------------------------------------------
def test_formula_counts_implicit_hydrogens_without_addhs():
    """不 AddHs 也要算对：隐式氢靠 GetTotalNumHs() 补齐。"""
    for smiles, expected in [
        ("CCO", {"C": 2, "H": 6, "O": 1}),
        ("c1ccccc1", {"C": 6, "H": 6}),
        ("CC(=O)[O-]", {"C": 2, "H": 3, "O": 2}),
        ("C=O", {"C": 1, "H": 2, "O": 1}),
    ]:
        mol = Chem.MolFromSmiles(smiles)
        assert formula_from_mol(mol) == expected, f"{smiles} 的分子式不对"


def test_formula_does_not_double_count_explicit_hydrogens():
    """显式氢已经占原子槽位，不能再按隐式氢数一遍。"""
    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    assert formula_from_mol(mol) == {"C": 2, "H": 6, "O": 1}
