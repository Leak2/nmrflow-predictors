"""¹³C：酮的遮蔽顺序、尿素/氨基甲酸酯、甲酰卤/硫酯/甲醛、中性甲酸。

为什么单独一个文件
------------------
这一批错误的共同点是**规则在表里但从来不生效**，或者**表里根本没有条目**：

1. ``ketone_aryl`` / ``ketone_unsat`` 一直就写在表里，却排在 ``ketone_aliphatic``
   之后。functional 按表内顺序匹配、先命中先生效，而芳香酮/烯酮的 SMARTS 都是
   脂肪酮那条的子集，所以它们永远是死规则。苯乙酮 208.0（实测 197.0，+11）、
   丙烯酰苯 208.0（实测 190，+18）。

2. 尿素 N-C(=O)-N 被 ``amide`` 抢走（168.0，实测 162.5）。只把旧条目挪到前面
   会更差——旧值是 156.0，那是对苯基脲的数字，尿素会变成 −6.5。所以按实测
   拆成 aryl / 脂肪两档。

3. 氨基甲酸酯 N-C(=O)-O 掉到 ``ester``（171.0，实测 157.0，+14），因为
   ``urea_carbamate`` 只写了 N-C(=O)-N。

4. 硫酯 C(=O)S、甲酰卤、甲醛、中性甲酸在表里全无条目，一律掉到 ``[alkene]``
   的两端加和 123.3：硫代甲酸甲酯实测 190（错 67）、甲酰氟实测 155（错 32）、
   甲醛实测 50（错 73）、甲酸 166（错 12）。

下面的断言全部走 ``CarbonShiftPredictor`` 直连（纯 Tier A），不经 pipeline，
这样 HOSE 索引命不命中都不影响结论。每条都断言 ``provenance.key``：数值对上
但走了别的条目是最容易发生的静默回归。
"""

from __future__ import annotations

import pytest
from rdkit import Chem

from nmrflow.mol.equivalence import carbon_groups
from nmrflow.mol.prepare import prepare
from nmrflow.predict.shift_13c import CarbonShiftPredictor


def _carbonyl_signal(smiles: str, smarts: str = "[CX3](=[OX1])"):
    """按 SMARTS 定位羰基碳，返回它的 ¹³C 信号。"""
    prep = prepare(smiles)
    patt = Chem.MolFromSmarts(smarts)
    match = prep.heavy.GetSubstructMatch(patt)
    if not match:
        raise AssertionError(f"{smiles} 里没有匹配 {smarts} 的原子")
    target = match[0]

    groups = carbon_groups(prep, 0)
    sigs = CarbonShiftPredictor().predict(prep, groups, "CDCl3")
    for group, sig in zip(groups, sigs):
        if target in group.heavy_indices:
            return sig
    raise AssertionError(f"{smiles}: 找不到原子 {target} 的 ¹³C 信号")


# ---------------------------------------------------------------------------
# 酮：芳香酮 / 烯酮必须能在脂肪酮之前命中
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "smiles,label,expected",
    [
        ("CC(=O)c1ccccc1", "苯乙酮", 197.0),
        ("O=C(c1ccccc1)c1ccccc1", "二苯甲酮", 196.0),
        ("CC(=O)c1ccc(C)cc1", "对甲基苯乙酮", 197.5),
    ],
)
def test_aryl_ketone_uses_dedicated_rule(smiles, label, expected):
    """芳香酮不能再被 ketone_aliphatic 抢成 208.0。"""
    sig = _carbonyl_signal(smiles)
    assert sig.provenance.key == "functional.ketone_aryl", f"{label} 走的是 {sig.provenance.key}"
    assert abs(sig.shift - expected) <= 3.0, f"{label} 预测 {sig.shift}，实测 {expected}"


@pytest.mark.parametrize(
    "smiles,label,expected",
    [
        # 芳基取代的烯酮：查尔酮骨架，190 一带
        ("O=C(C=C)c1ccccc1", "丙烯酰苯", 190.0),
        ("O=C(C=Cc1ccccc1)c1ccccc1", "查尔酮", 190.0),
    ],
)
def test_conjugated_ketone_with_aryl_uses_aryl_rule(smiles, label, expected):
    sig = _carbonyl_signal(smiles)
    assert sig.provenance.key == "functional.ketone_unsat_aryl", f"{label} 走的是 {sig.provenance.key}"
    assert abs(sig.shift - expected) <= 3.0, f"{label} 预测 {sig.shift}，实测 {expected}"


@pytest.mark.parametrize(
    "smiles,label,expected",
    [
        ("CC(=O)C=C", "甲基乙烯基酮", 198.0),
        ("CC(=O)C=CC", "丙烯基甲基酮", 198.0),
    ],
)
def test_conjugated_ketone_without_aryl_uses_alkyl_rule(smiles, label, expected):
    """烷基烯酮比芳基烯酮高 8 ppm，不能共用 190。"""
    sig = _carbonyl_signal(smiles)
    assert sig.provenance.key == "functional.ketone_unsat", f"{label} 走的是 {sig.provenance.key}"
    assert abs(sig.shift - expected) <= 3.0, f"{label} 预测 {sig.shift}，实测 {expected}"


@pytest.mark.parametrize(
    "smiles,label,expected",
    [
        ("CC(=O)C", "丙酮", 206.0),
        ("CC(=O)CC", "丁酮", 209.0),
        ("O=C1CCCCC1", "环己酮", 210.0),
        ("O=C(C)Cc1ccccc1", "苯基丙酮", 206.0),
    ],
)
def test_aliphatic_ketone_still_uses_aliphatic_rule(smiles, label, expected):
    """收紧顺序不能把普通脂肪酮也带走（苯基丙酮的羰基两侧都是 sp3 碳）。"""
    sig = _carbonyl_signal(smiles)
    assert sig.provenance.key == "functional.ketone_aliphatic", f"{label} 走的是 {sig.provenance.key}"
    assert abs(sig.shift - expected) <= 3.0, f"{label} 预测 {sig.shift}，实测 {expected}"


def test_ketone_and_aldehyde_do_not_cross_match():
    """酮与醛必须各走各的条目。"""
    assert _carbonyl_signal("CC(=O)C").provenance.key == "functional.ketone_aliphatic"
    assert _carbonyl_signal("CC=O").provenance.key == "functional.aldehyde"


# ---------------------------------------------------------------------------
# 尿素 / 氨基甲酸酯
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "smiles,label,expected",
    [
        ("NC(=O)N", "尿素", 162.5),
        ("CNC(=O)N", "甲基脲", 160.0),
        ("CNC(=O)NC", "1,3-二甲基脲", 158.6),
    ],
)
def test_aliphatic_urea_uses_urea_rule(smiles, label, expected):
    """尿素族不能再落到 amide 的 168.0。"""
    sig = _carbonyl_signal(smiles)
    assert sig.provenance.key == "functional.urea", f"{label} 走的是 {sig.provenance.key}"
    assert abs(sig.shift - expected) <= 3.0, f"{label} 预测 {sig.shift}，实测 {expected}"


def test_aryl_urea_uses_aryl_rule():
    """苯基脲实测 155.5，比脂肪脲低 5 ppm 以上，需要单独一档。"""
    sig = _carbonyl_signal("O=C(N)Nc1ccccc1")
    assert sig.provenance.key == "functional.urea_aryl"
    assert abs(sig.shift - 155.5) <= 2.0


def test_urea_value_is_not_the_old_carbamate_constant():
    """旧的 156.0 只对苯基脲准，尿素会用出 −6.5 的误差。"""
    urea = _carbonyl_signal("NC(=O)N")
    assert abs(urea.shift - 162.5) <= 2.0, "尿素回到 156 一带说明用了旧的单值"
    phenyl = _carbonyl_signal("O=C(N)Nc1ccccc1")
    assert urea.shift > phenyl.shift + 4.0


@pytest.mark.parametrize(
    "smiles,label,expected",
    [
        ("CNC(=O)OC", "氨基甲酸甲酯", 157.0),
        ("CCOC(=O)N", "氨基甲酸乙酯", 157.0),
    ],
)
def test_carbamate_is_not_captured_by_ester(smiles, label, expected):
    """N-C(=O)-O 原来掉到 ester 的 171.0，错 14 ppm。"""
    sig = _carbonyl_signal(smiles)
    assert sig.provenance.key == "functional.carbamate", f"{label} 走的是 {sig.provenance.key}"
    assert abs(sig.shift - expected) <= 3.0, f"{label} 预测 {sig.shift}，实测 {expected}"


@pytest.mark.parametrize(
    "smiles,label",
    [("CC(=O)N", "乙酰胺"), ("CC(=O)Nc1ccccc1", "乙酰苯胺"), ("NC(=O)c1ccccc1", "苯甲酰胺")],
)
def test_plain_amide_unchanged(smiles, label):
    """普通酰胺不能被动到。"""
    sig = _carbonyl_signal(smiles, "[CX3](=[OX1])[NX3]")
    assert sig.provenance.key == "functional.amide", f"{label} 走的是 {sig.provenance.key}"
    assert abs(sig.shift - 168.0) <= 0.1


def test_ester_and_carbamate_do_not_cross_match():
    """乙酸乙酯仍是酯，氨基甲酸酯走专用条目。"""
    assert _carbonyl_signal("CCOC(=O)C").provenance.key == "functional.ester"
    assert _carbonyl_signal("CNC(=O)OC").provenance.key == "functional.carbamate"


# ---------------------------------------------------------------------------
# 甲酰卤 / 硫酯 / 甲醛
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "smiles,label,expected",
    [
        ("O=CBr", "甲酰溴", 160.0),
        ("O=CF", "甲酰氟", 155.0),
    ],
)
def test_formyl_halide_has_its_own_rule(smiles, label, expected):
    """甲酰溴/甲酰氟原来掉到 alkene 的 123.3，错 30 ppm 以上。"""
    sig = _carbonyl_signal(smiles)
    assert sig.provenance.key == "functional.formyl_halide", f"{label} 走的是 {sig.provenance.key}"
    assert abs(sig.shift - expected) <= 5.0, f"{label} 预测 {sig.shift}，实测 {expected}"


def test_formyl_chloride_keeps_acid_chloride_rule():
    """甲酰氯走 acid_chloride 只有 −2 ppm，不能被 formyl_halide 捞走。"""
    sig = _carbonyl_signal("O=CCl")
    assert sig.provenance.key == "functional.acid_chloride", f"走的是 {sig.provenance.key}"
    assert abs(sig.shift - 172.0) <= 5.0


@pytest.mark.parametrize("smiles,label", [("CC(=O)Cl", "乙酰氯"), ("CC(=O)Br", "乙酰溴")])
def test_acyl_halide_unchanged(smiles, label):
    """非甲酰的酰卤不受影响（乙酰溴本来就没有条目，这里只要求不是甲酰卤）。"""
    sig = _carbonyl_signal(smiles)
    assert sig.provenance.key != "functional.formyl_halide", f"{label} 被甲酰卤规则误捕"


@pytest.mark.parametrize(
    "smiles,label,expected",
    [
        ("O=CSC", "硫代甲酸甲酯", 190.0),
        ("O=C(Sc1ccccc1)c1ccccc1", "硫代苯甲酸苯酯", 190.0),
        ("CC(=O)SC", "硫代乙酸甲酯", 195.0),
    ],
)
def test_thioester_has_its_own_rule(smiles, label, expected):
    """表里原本完全没有 thioester，C(=O)S 一律掉到 alkene 的 123.3。"""
    sig = _carbonyl_signal(smiles)
    assert sig.provenance.key == "functional.thioester", f"{label} 走的是 {sig.provenance.key}"
    assert abs(sig.shift - expected) <= 6.0, f"{label} 预测 {sig.shift}，实测 {expected}"


def test_thioester_and_ester_do_not_cross_match():
    assert _carbonyl_signal("O=CSC").provenance.key == "functional.thioester"
    assert _carbonyl_signal("COC(=O)C").provenance.key == "functional.ester"


def test_formaldehyde_is_anchored():
    """甲醛是 [CX3H2]，两条醛规则都匹配不上，原本掉到 123.3（实测 50）。"""
    prep = prepare("C=O")
    groups = carbon_groups(prep, 0)
    sigs = CarbonShiftPredictor().predict(prep, groups, "CDCl3")
    assert len(sigs) == 1
    assert sigs[0].provenance.key == "functional.formaldehyde", f"走的是 {sigs[0].provenance.key}"
    assert abs(sigs[0].shift - 50.0) <= 3.0


@pytest.mark.parametrize(
    "smiles,label,expected",
    [
        ("CC=O", "乙醛", 200.0),
        ("CCC=O", "丙醛", 202.0),
        ("CC(C)(C)C=O", "特戊醛", 205.0),
    ],
)
def test_aldehyde_still_matches(smiles, label, expected):
    """普通醛不能被甲醛规则抢走。"""
    sig = _carbonyl_signal(smiles)
    assert sig.provenance.key == "functional.aldehyde", f"{label} 走的是 {sig.provenance.key}"
    assert abs(sig.shift - expected) <= 5.0, f"{label} 预测 {sig.shift}，实测 {expected}"


# ---------------------------------------------------------------------------
# 中性甲酸
# ---------------------------------------------------------------------------
def test_formic_acid_has_its_own_rule():
    """甲酸 166.0，乙酸 178.0，差 12 ppm，不能共用一个常数。"""
    sig = _carbonyl_signal("O=CO")
    assert sig.provenance.key == "functional.formic_acid", f"走的是 {sig.provenance.key}"
    assert abs(sig.shift - 166.0) <= 2.0


@pytest.mark.parametrize(
    "smiles,label,expected",
    [
        ("CC(=O)O", "乙酸", 178.0),
        ("CCC(=O)O", "丙酸", 180.0),
        ("O=C(O)c1ccccc1", "苯甲酸", 172.5),
    ],
)
def test_other_carboxylic_acids_unchanged(smiles, label, expected):
    sig = _carbonyl_signal(smiles)
    assert not sig.provenance.key.startswith("functional.formic_acid"), f"{label} 被甲酸规则误捕"
    assert abs(sig.shift - expected) <= 3.0, f"{label} 预测 {sig.shift}，实测 {expected}"


def test_formic_acid_and_formate_do_not_cross_match():
    """中性甲酸与甲酸根各走各的（甲酸根 171.8 在 0.3.5 已锚定）。"""
    acid = _carbonyl_signal("O=CO")
    anion = _carbonyl_signal("O=C[O-].[Na+]")
    assert acid.provenance.key == "functional.formic_acid"
    assert anion.provenance.key == "functional.carboxylate_formate"


# ---------------------------------------------------------------------------
# CF3 连芳环
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "smiles,label",
    [
        ("FC(F)(F)c1ccccc1", "三氟甲苯"),
        ("FC(F)(F)c1ccc(Cl)cc1", "对氯三氟甲苯"),
    ],
)
def test_cf3_on_aryl_uses_aryl_rule(smiles, label):
    """CF3_aryl 的 SMARTS 少了一对括号，芳环挂在 F 上 → 命中为空。"""
    prep = prepare(smiles)
    patt = Chem.MolFromSmarts("[CX4](F)(F)(F)[c]")
    match = prep.heavy.GetSubstructMatch(patt)
    assert match, f"{label} 匹配不到 CF3-芳环"

    target = match[0]
    groups = carbon_groups(prep, 0)
    sigs = CarbonShiftPredictor().predict(prep, groups, "CDCl3")
    for group, sig in zip(groups, sigs):
        if target in group.heavy_indices:
            assert sig.provenance.key == "functional.CF3_aryl", f"{label} 走的是 {sig.provenance.key}"
            assert abs(sig.shift - 124.0) <= 2.0
            return
    raise AssertionError(f"{label}: 找不到 CF3 碳的信号")


def test_cf3_alkyl_unchanged():
    """非芳基的 CF3 仍走 CF3_alkyl。"""
    prep = prepare("FC(F)(F)C")
    groups = carbon_groups(prep, 0)
    sigs = CarbonShiftPredictor().predict(prep, groups, "CDCl3")
    assert sigs[0].provenance.key == "functional.CF3_alkyl"
