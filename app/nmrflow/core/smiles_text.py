"""SMILES 文本行的解析：注释剥离。

``#`` 在 SMILES 里是三键（``CC#N`` 乙腈、``C#C`` 乙炔、``N#Cc1ccccc1`` 苯甲腈），
同时又是本项目输入文件里的行注释符。两者只能靠"``#`` 前面有没有空白"区分：

- ``CCO    # 乙醇``  -> ``#`` 前有空白 -> 注释，剩 ``CCO``
- ``# 基础链状``     -> ``#`` 在行首   -> 整行注释
- ``CC#N``          -> ``#`` 紧贴原子 -> 三键，原样保留
- ``C#C#乙炔``       -> 无法区分，按 SMILES 处理 -> RDKit 解析失败 -> 被 CLI 跳过并报错

**不要**在解析失败时回退到"按 ``#`` 截断"：那正是把乙腈预测成乙烷的成因。
"""

from __future__ import annotations

import re

#: 行首或空白之后的 ``#`` 到行尾视为注释。
_COMMENT = re.compile(r"(?:^|\s)#.*$")


def strip_comment(line: str) -> str:
    """去掉一行里的注释，返回去空白后的 SMILES（可能是空串）。"""
    return _COMMENT.sub("", line).strip()


def read_smiles_lines(text: str) -> list[str]:
    """把多行文本拆成 SMILES 列表，跳过空行与纯注释行。"""
    out: list[str] = []
    for raw in text.splitlines():
        line = strip_comment(raw)
        if line:
            out.append(line)
    return out
