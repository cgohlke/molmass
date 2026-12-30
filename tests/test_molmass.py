# test_molmass.py

# Copyright (c) 1990-2027, Christoph Gohlke
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# * Redistributions of source code must retain the above copyright
#   notice, this list of conditions and the following disclaimer.
# * Redistributions in binary form must reproduce the above copyright
#   notice, this list of conditions and the following disclaimer in the
#   documentation and/or other materials provided with the distribution.
# * Neither the name of the copyright holders nor the names of any
#   contributors may be used to endorse or promote products derived
#   from this software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
# ARE DISCLAIMED.  IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE
# LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
# CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
# SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
# INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
# CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
# ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
# POSSIBILITY OF SUCH DAMAGE.

# Any code or documentation derived from this source or its documentation,
# including ports, translations, and reimplementations, whether produced by
# humans or AI, MUST retain the above copyright notice and the license text.

"""Unittests for the molmass package.

:Version: 2027.1.1

"""

from __future__ import annotations

import dataclasses
import math
import re
import sqlite3
import threading
import typing
import urllib.error
import urllib.request
from typing import Any

import pytest

import molmass
from molmass import (
    ADDUCTS,
    ELEMENTS,
    GROUPS,
    PROTON,
    Composition,
    CompositionItem,
    DensityUnit,
    Element,
    Formula,
    FormulaError,
    Isotope,
    MassUnit,
    Spectrum,
    SpectrumEntry,
    VolumeUnit,
    __version__,
    analyze,
    dilution,
    format_charge,
    from_elements,
    from_fractions,
    from_oligo,
    from_peptide,
    from_sequence,
    from_string,
    hill_sorted,
    join_charge,
    main,
    mass_charge_ratio,
    split_charge,
    web,
)
from molmass.elements import Elements, sqlite_script
from molmass.molmass import gcd, precision_digits


@pytest.mark.skipif(__doc__ is None, reason='__doc__ is None')
def test_version() -> None:
    """Assert molmass versions match docstrings."""
    ver = ':Version: ' + __version__
    assert __doc__ is not None
    assert molmass.__doc__ is not None
    assert ver in __doc__
    assert ver in molmass.__doc__


def test_empty() -> None:
    """Test Formula('')."""
    with pytest.raises(FormulaError):
        Formula('', allow_empty=False)

    with pytest.raises(FormulaError):
        Formula(' ', allow_empty=False)

    f = Formula('', allow_empty=True)
    assert f.formula == ''
    assert f.expanded == ''
    assert f.empirical == ''
    assert f.atoms == 0
    assert f.gcd == 1
    assert f.charge == 0
    assert f.mass == 0.0
    assert f.monoisotopic_mass == 0.0
    assert f.nominal_mass == 0
    assert f.mz == 0
    assert f.isotope.mass == 0.0
    assert f.isotope.massnumber == 0
    assert f.isotope.abundance == 1.0

    composition = f.composition()
    assert composition.astuple() == ()
    assert composition.asdict() == {}
    assert len(composition) == 0
    assert str(composition) == ''
    assert repr(composition) == 'Composition([])'

    spectrum = f.spectrum(min_fraction=1e-9, min_intensity=1e-9)
    assert len(spectrum) == 0
    assert spectrum.asdict() == {}
    assert spectrum.mean == 0.0
    assert str(spectrum) == ''
    assert repr(spectrum) == 'Spectrum({})'
    with pytest.raises(ValueError):
        _ = spectrum.range
    with pytest.raises(ValueError):
        _ = spectrum.peak


def test_etoh() -> None:
    """Test Formula('EtOH')."""
    f = Formula('EtOH')
    assert f.formula == 'C2H6O'
    assert f.expanded == '(C2H5)OH'
    assert f.empirical == 'C2H6O'
    assert f.atoms == 9
    assert f.gcd == 1
    assert f.charge == 0
    assert f.mass == pytest.approx(46.068531)
    assert f.monoisotopic_mass == pytest.approx(46.04186481066)
    assert f.nominal_mass == 46
    assert f.mz == pytest.approx(46.068531)
    assert f.isotope.mass == pytest.approx(46.04186481066)
    assert f.isotope.massnumber == 46
    assert f.isotope.abundance == pytest.approx(0.9756627354527866)

    composition = f.composition()
    assert str(composition).startswith(
        'Element  Count  Relative mass  Fraction %'
    )
    assert repr(composition).startswith('<Composition(')
    assert len(composition) == 3
    expected_composition = (
        ('C', 2, 24.02148, 0.5214292593788155),
        ('H', 6, 6.047646, 0.13127499116479316),
        ('O', 1, 15.999405, 0.34729574945639136),
    )
    for a, b in zip(composition.astuple(), expected_composition, strict=True):
        assert a == pytest.approx(b)

    spectrum = f.spectrum(min_fraction=1e-9, min_intensity=1e-9)
    assert isinstance(spectrum[46], SpectrumEntry)
    assert str(spectrum).startswith(
        'A   Relative mass  Fraction %  Intensity %'
    )
    assert repr(spectrum).startswith('<Spectrum({46: [46, 46.041')
    assert len(spectrum) == 6
    expected_spectrum = {
        46: (46.04186481066, 0.9756627354527866, 100.0, 46.04186481066),
        47: (
            47.04532293096257,
            0.022149945780234485,
            2.2702461593918635,
            47.04532293096257,
        ),
        48: (
            48.046291726868986,
            0.002142167346900965,
            0.21956023009393977,
            48.046291726868986,
        ),
        49: (
            49.04956894192418,
            4.4886295288353736e-05,
            0.004600595437061851,
            49.04956894192418,
        ),
        50: (
            50.053151542441945,
            2.6452603656753454e-07,
            2.711244643824313e-05,
            50.053151542441945,
        ),
        51: (
            51.05909655320065,
            1.6186163397759485e-10,
            1.6589916586542372e-08,
            51.05909655320065,
        ),
    }
    assert spectrum.asdict().keys() == expected_spectrum.keys()
    for k, v in spectrum.asdict().items():
        assert v == pytest.approx(expected_spectrum[k], rel=1e-9), k

    assert spectrum.mean == pytest.approx(46.06852121798895, abs=1e-9)
    assert spectrum.peak.astuple() == pytest.approx(
        (
            46,
            46.04186481066,
            0.9756627354527866,
            100.0,
            46.04186481066,
        )
    )


@pytest.mark.parametrize(
    ('formula', 'empirical', 'mass'),
    [
        (
            ''.join(e.symbol for e in ELEMENTS),
            (
                'CHAcAgAlAmArAsAtAuBBaBeBhBiBkBrCaCdCeCfClCmCoCrCsCuDbDyErEsEu'
                'FFeFmFrGaGdGeHeHfHgHoHsIInIrKKrLaLiLrLuMdMgMnMoMtNNaNbNdNeNi'
                'NoNpOOsPPaPbPdPmPoPrPtPuRaRbReRfRhRnRuSSbScSeSgSiSmSnSrTaTbTc'
                'TeThTiTlTmUVWXeYYbZnZr'
            ),
            14693.181589000998,
        ),
        ('', '', 0.0),
        ('1H+', '[[1H]]+', PROTON.mass),
        ('12C', '[12C]', 12.0),
        ('12CC', 'C[12C]', 24.01074),
        ('SO4_2-', '[O4S]2-', 96.06351715981813),
        ('[SO4]2_4-', '[O4S]2-', 192.12703431963627),
        ('[CHNOP[13C]]2-', '[C[13C]HNOP]2-', 87.003),
        ('[CHNOP[13C]]_2-', '[C[13C]HNOP]2-', 87.003),
        ('CHNOP[13C]-2', '[C[13C]HNOP]2-', 87.003),
        ('Co(Bpy)(CO)4', 'C14H8CoN2O4', 327.158108),
        ('CH3CH2Cl', 'C2H5Cl', 64.514085),
        ('C1000H1000', 'CH', 13018.68),
        ('Ru2(CO)8', 'C4O4Ru', 426.22116),
        ('RuClH(CO)(PPh3)3', 'C55H46ClOP3Ru', 952.399576994),
        ('PhSiMe3', 'C9H14Si', 150.293334),
        ('Ph(CO)C(CH3)3', 'C11H14O', 162.228719),
        ('HGlyGluTyrOH', 'C16H21N3O7', 367.354545),
        ('HCysTyrIleGlnAsnCysProLeuNH2', 'C41H65N11O11S2', 952.153293),
        ('CGCGAATTCGCG', 'C116H148N46O73P12', 3726.371154976),
        ('MDRGEQGLLK', 'C47H83N15O16S', 1146.319708),
        ('CDCl3', 'C[2H]Cl3', 120.38354177811999),
        ('[13C]Cl4', '[13C]Cl4', 154.81495483507),
        ('C5(PhBu(EtCHBr)2)3', 'C53H78Br6', 1194.609618),
        ('AgCuRu4(H)2[CO]12{PPh3}2', 'C48H32AgCuO12P2Ru4', 1438.404215996),
        ('PhNH2.HCl', 'C6H8ClN', 129.587571),
        ('NH3.BF3', 'BF3H3N', 84.8367355),
        ('CuSO4.5H2O', 'CuH10O9S', 249.68485),
        ('5*H2O+CuSO4', 'CuH10O9S', 249.68485),
        ('5*H2O', 'H2O', 90.076435),
        (
            'HCysp(Trt)Tyrp(Tbu)IleGlnp(Trt)Asnp(Trt)ProLeuGlyNH2',
            'C101H113N11O11S',
            1689.114061,
        ),
    ],
)
def test_formulas_mass(formula: str, empirical: str, mass: float) -> None:
    """Test valid formulas."""
    f = Formula(formula)
    assert f.empirical == empirical
    assert f.mass == pytest.approx(mass)
    f.spectrum()
    str(f)


@pytest.mark.parametrize(
    'formula',
    [
        # '',
        '()',
        '2',
        'a',
        '(a)',
        'C:H',
        'H:',
        'C[H',
        'H)2',
        'A',
        'Aa',
        '2lC',
        '1C',
        '[11C]',
        'H0',
        '()0',
        '(H)0C',
        'Ox: 0.26, 30Si: 0.74',
        'H^++',
        '[CHNOP[13C]]__2-',
        'O2_-2',
        'C+a',
        'peptide(XZ)',
        'peptide(gg)',
        'ssdna(AXT)',
        'dsdna(AXT)',
        'dsrna(AT)',
        '(H]',
        '[H)',
        '{H>',
        '(C[H)]',
        '+',
        '-',
        '_2-',
        '[]+',
        'C()',
        'C()5',
        'C[]H',
        '(C())',
        # issue #24
        'C1.5',
        'H2O.5',
        'C1.2.3H',
        'C+5*',
    ],
)
def test_formulas_invalid(formula: str) -> None:
    """Test invalid formulas."""
    with pytest.raises(FormulaError):
        _ = Formula(formula).empirical


@pytest.mark.parametrize(('key', 'value'), GROUPS.items())
def test_formula_groups(key: str, value: str) -> None:
    """Test GROUPS is consistent and keys are not valid formulas."""
    assert Formula(key).formula == value
    with pytest.raises(FormulaError):
        _ = Formula(key, parse_groups=False).empirical


@pytest.mark.parametrize('value', ADDUCTS.values(), ids=list(ADDUCTS))
def test_adducts(value: str) -> None:
    """Test ADDUCTS values are formulas in Hill notation."""
    assert Formula(value).formula == value


@pytest.mark.parametrize(
    ('formula', 'message', 'detail'),
    [
        ('abc', 'unexpected character', 'abc\n^'),
        ('(H2O)2-H2O', 'subtraction not allowed', '(H2O)2-H2O\n......^'),
        ('[11C]', 'unknown isotope', '[11C]\n.^'),
        ('O: 0;26, 30Si: 0.74', 'invalid list of mass fractions', ''),
        ('H^++', 'unexpected character', 'H^\n.^'),
        ('peptide(XZ)', 'unknown sequence item', 'XZ\n^'),
        ('(H]', 'mismatched parentheses', '(H]\n^'),
        ('C()2', 'empty brackets', 'C()2\n.^'),
        ('+', 'charge without formula', '+\n^'),
    ],
)
def test_formula_error(formula: str, message: str, detail: str) -> None:
    """Test Formula errors."""
    with pytest.raises(FormulaError) as excinfo:
        _ = Formula(formula).formula
    assert message in str(excinfo.value)
    assert detail in str(excinfo.value)


@pytest.mark.parametrize(
    ('formula', 'expected'),
    [
        # elements and counts
        ('H2O', 'H2O'),
        ('D2O', '[2H]2O'),
        # isotopes
        ('[30Si]3O2', '[30Si]3O2'),
        # ion charges
        ('[AsO4]3-', '[AsO4]3-'),
        ('O2-2', '[O2]2-'),
        # abbreviations of chemical groups
        ('EtOH', '(C2H5)OH'),
        # simple arithmetic
        ('(COOH)2', '(COOH)2'),
        ('CuSO4.5H2O', 'CuSO4(H2O)5'),
        # relative element weights
        ('O: 0.26, 30Si: 0.74', 'O2[30Si]3'),
        # nucleotide sequences
        (
            'CGCGAATTCGCG',
            '((C10H12N5O5P)2(C9H12N3O6P)4(C10H12N5O6P)4(C10H13N2O7P)2H2O)',
        ),
        (
            'dsrna(CCUU)',
            '((C10H12N5O6P)2(C9H12N3O7P)2(C10H12N5O7P)2(C9H11N2O8P)2(H2O)2)',
        ),
        # peptide sequences
        (
            'MDRGEQGLLK',
            (
                '((C4H5NO3)(C5H7NO3)(C2H3NO)2(C6H12N2O)'
                '(C6H11NO)2(C5H9NOS)(C5H8N2O2)(C6H12N4O)H2O)'
            ),
        ),
        ('peptide(CPK)', '((C3H5NOS)(C6H12N2O)(C5H7NO)H2O)'),
    ],
)
def test_formula_repr(formula: str, expected: str) -> None:
    """Test repr(Formula)."""
    assert repr(Formula(formula)) == f'Formula({expected!r})'


@pytest.mark.parametrize(
    ('formula', 'expected'),
    [
        ('H', {'H': {0: 1}}),
        ('[2H]2O', {'O': {0: 1}, 'H': {2: 2}}),
    ],
)
def test_formula_elements(
    formula: str, expected: dict[str, dict[int, int]]
) -> None:
    """Test Formula._elements property."""
    assert Formula(formula)._elements == expected


@pytest.mark.parametrize(
    ('formula', 'expected'),
    [
        ('BrC2H5', 'C2H5Br'),
        ('[(CH3)3Si2]2NNa', 'C6H18NNaSi4'),
        ('C2H2O+2H2O', 'C2H6O3'),
        ('H2O+2H2O', 'H6O3'),
        ('CH3COOH+2CH3COOH', 'C6H12O6'),
        ('[13C][12C]+', '[[12C][13C]]+'),
    ],
)
def test_formula_formula(formula: str, expected: str) -> None:
    """Test Formula.formula property."""
    assert Formula(formula).formula == expected


@pytest.mark.parametrize(
    ('formula', 'expected'),
    [
        ('H2O', 'H2O'),
        ('C6H12O6', 'CH2O'),
        ('[SO4]2_4-', '[O4S]2-'),
    ],
)
def test_formula_empirical(formula: str, expected: str) -> None:
    """Test Formula.empirical property."""
    assert Formula(formula).empirical == expected


@pytest.mark.parametrize(
    ('formula', 'expected'),
    [
        ('EtOH', '(C2H5)OH'),
        ('CuSO4.5H2O', 'CuSO4(H2O)5'),
        ('WQ', '((C5H8N2O2)(C11H10N2O)H2O)'),
    ],
)
def test_formula_expanded(formula: str, expected: str) -> None:
    """Test Formula.expanded property."""
    assert Formula(formula).expanded == expected


@pytest.mark.parametrize(
    ('formula', 'expected'),
    [
        ('CH3COOH', 8),
        ('WQ', 44),
    ],
)
def test_formula_atoms(formula: str, expected: int) -> None:
    """Test Formula.atoms property."""
    assert Formula(formula).atoms == expected


@pytest.mark.parametrize(
    ('formula', 'expected'),
    [
        ('H2O', 0),
        ('SO4_2-', -2),
        ('[13C][12C]+', 1),
        ('GG+', 1),
        ('WQ_2-', -2),
    ],
)
def test_formula_charge(formula: str, expected: int) -> None:
    """Test Formula.charge property."""
    assert Formula(formula).charge == expected


@pytest.mark.parametrize(
    ('formula', 'expected'),
    [
        ('H2O', 1),
        ('H2', 2),
        ('C6H12O6', 6),
    ],
)
def test_formula_gcd(formula: str, expected: int) -> None:
    """Test Formula.gcd property."""
    assert Formula(formula).gcd == expected


@pytest.mark.parametrize(
    ('formula', 'expected'),
    [
        ('H', 1.007941),
        ('H+', 1.007392),
        ('SO4_2-', 96.06351),
        ('12C', 12.0),
        ('C8H10N4O2', 194.1909),
        ('C48H32AgCuO12P2Ru4', 1438.404216),
    ],
)
def test_formula_mass(formula: str, expected: float) -> None:
    """Test Formula.mass property."""
    assert Formula(formula).mass == pytest.approx(expected)


@pytest.mark.parametrize(
    ('formula', 'expected'),
    [
        ('C8H10N4O2', 194.08037),
    ],
)
def test_formula_monoisotopic_mass(formula: str, expected: float) -> None:
    """Test Formula.monoisotopic_mass property."""
    assert Formula(formula).monoisotopic_mass == pytest.approx(expected)


@pytest.mark.parametrize(
    ('formula', 'expected'),
    [
        ('C8H10N4O2', 194),
    ],
)
def test_formula_nominal_mass(formula: str, expected: int) -> None:
    """Test Formula.nominal_mass property."""
    assert Formula(formula).nominal_mass == expected


@pytest.mark.parametrize(
    ('formula', 'expected'),
    [
        ('H', 1.007941),
        ('H+', 1.007392),
        ('SO4_2-', 48.03175),
    ],
)
def test_formula_mz(formula: str, expected: float) -> None:
    """Test Formula.mz property."""
    assert Formula(formula).mz == pytest.approx(expected)


@pytest.mark.parametrize(
    ('formula', 'expected'),
    [
        ('C', Isotope(12.0, 0.9893, 12)),
        ('13C', Isotope(13.003355, 1.0, 13)),
        ('[13C]C', Isotope(25.003355, 0.9893, 25)),
        ('D2O', Isotope(20.023118, 0.99757, 20)),
        ('SO4_2-', Isotope(95.952826812, 0.9407, 96, -2)),
        ('C48H32AgCuO12P2Ru4', Isotope(1439.588966, 0.0020507511, 1440)),
    ],
)
def test_formula_isotope(formula: str, expected: Isotope) -> None:
    """Test Formula.isotope property."""
    isotope = Formula(formula).isotope
    assert isinstance(isotope, Isotope)
    str(isotope)
    repr(isotope)
    assert isotope.mass == pytest.approx(expected.mass)
    assert isotope.abundance == pytest.approx(expected.abundance)
    assert isotope.massnumber == expected.massnumber
    assert isotope.charge == expected.charge


def test_formula_isotope_copy() -> None:
    """Test Formula.isotope cannot modify formula."""
    f = Formula('C')
    f.isotope.mass = 0.0
    assert f.monoisotopic_mass == 12.0
    assert f.isotope.mass == 12.0


def test_formula_composition() -> None:
    """Test Formula.composition method."""
    composition = Formula('[12C][13C]C').composition()

    composition.astuple()
    composition.asdict()

    assert 'Element  Count  Relative mass  Fraction %' in str(composition)
    assert '12C' in str(composition)
    assert '13C' in str(composition)
    assert isinstance(composition, Composition)
    assert repr(composition).startswith("<Composition([('C', 1, 12.0")
    assert len(composition) == 3
    assert len(list(composition.items())) == 3
    assert len(list(composition.keys())) == 3
    assert len(list(composition.values())) == 3

    item = composition['C']
    assert isinstance(item, CompositionItem)
    repr(item)
    str(item)
    assert item.symbol == 'C'
    assert item.count == 1
    assert item.mass == pytest.approx(12.010740)
    assert item.fraction == pytest.approx(0.324490982)
    assert item.astuple() == (
        item.symbol,
        item.count,
        item.mass,
        item.fraction,
    )
    assert composition.astuple()[0] == item.astuple()
    assert composition.asdict()['C'] == item.astuple()[1:]

    item = composition['12C']
    assert item.symbol == '12C'
    assert item.count == 1
    assert item.mass == 12.0
    assert item.fraction == pytest.approx(0.324201)
    assert composition.astuple()[1] == item.astuple()
    assert composition.asdict()['12C'] == item.astuple()[1:]

    composition = Formula('[12C][13C]C+').composition(isotopic=False)
    assert '12C' not in str(composition)
    item = composition['e-']
    assert item.symbol == 'e-'
    assert item.count == -1
    item = composition['C']
    assert item.symbol == 'C'
    assert item.count == 3
    assert item.mass == pytest.approx(37.014095)
    # atoms outweigh the ion by one electron; the e- fraction is negative
    assert item.fraction == pytest.approx(1.000014821057817)
    assert composition['e-'].fraction < 0.0
    assert composition.total.fraction == pytest.approx(1.0)
    assert composition.astuple()[0] == item.astuple()
    assert composition.asdict()['C'] == item.astuple()[1:]


@pytest.mark.parametrize(
    ('formula', 'min_intensity', 'mean', 'expected'),
    [
        ('D', 1e-16, 2.0141018, ((2, 2.0141018, 1.0, 100.0, 2.0141018),)),
        ('D2', 1e-16, 4.0282036, ((4, 4.0282036, 1.0, 100.0, 4.0282036),)),
        (
            'H',
            1e-16,
            1.0079408,
            (
                (1, 1.0078250, 0.999885, 100.0, 1.0078250),
                (2, 2.0141017, 0.000115, 0.0115013, 2.0141018),
            ),
        ),
        (
            'H+',
            1e-16,
            1.0073922,
            (
                (1, 1.0072765, 0.999885, 100.0, 1.0072764),
                (2, 2.0135532, 0.000115, 0.0115013, 2.0135532),
            ),
        ),
        (
            'DH',
            1e-16,
            3.0220425,
            (
                (3, 3.0219268, 0.999885, 100.0, 3.0219268),
                (4, 4.0282036, 0.000115, 0.0115013, 4.0282036),
            ),
        ),
        (
            'DHO',
            1e-16,
            19.0214475,
            (
                (19, 19.0168414, 0.9974553, 100.0, 19.0168414),
                (20, 20.0215362, 0.00049468, 0.04959389, 20.0215362),
                (21, 21.0210866, 0.00204981, 0.20550374, 21.0210866),
                (22, 22.0273632, 2.35750000e-07, 2.36351448e-05, 22.0273632),
            ),
        ),
        (
            'SO4_2-',
            0.1,
            96.0030982,
            (
                (96, 95.9528268, 0.9407006, 100.0, 47.9764134),
                (97, 96.9529958, 0.0088607, 0.9419271, 48.4764979),
                (98, 97.9499357, 0.0498331, 5.2974427, 48.9749678),
            ),
        ),
    ],
)
def test_formula_spectrum(
    formula: str,
    min_intensity: float,
    mean: float,
    expected: tuple[tuple[int, float, float, float, float], ...],
) -> None:
    """Test Formula.spectrum method."""
    spectrum = Formula(formula).spectrum(min_intensity=min_intensity)
    assert isinstance(spectrum, Spectrum)
    repr(spectrum)
    str(spectrum)

    assert spectrum.mean == pytest.approx(mean, abs=1e-6)

    for (k, v), e in zip(spectrum.items(), expected, strict=True):
        assert isinstance(v, SpectrumEntry)
        repr(v)
        str(v)
        assert k == e[0]
        assert v.massnumber == e[0]
        assert v.mass == pytest.approx(e[1], abs=1e-6)
        assert v.fraction == pytest.approx(e[2], abs=1e-6)
        assert v.intensity == pytest.approx(e[3], abs=1e-6)
        assert v.mz == pytest.approx(e[4], abs=1e-6)

    for (k, v1), e in zip(spectrum.asdict().items(), expected, strict=True):
        assert k == e[0]
        assert v1 == pytest.approx(e[1:], abs=1e-6)

    for a, b in zip(spectrum.astuple(), expected, strict=True):
        assert a == pytest.approx(b, abs=1e-6)

    expected_peak = SpectrumEntry(*expected[0]).astuple()
    assert spectrum.peak.astuple() == pytest.approx(expected_peak, abs=1e-6)

    assert spectrum.range == (expected[0][0], expected[-1][0])


def test_formula_spectrum_min_fraction() -> None:
    """Test Formula.spectrum min_fraction argument."""
    f = Formula('H2O')
    assert len(f.spectrum(min_fraction=1.0, min_intensity=1)) == 0
    for min_fraction in (-0.1, 1.1, math.nan):
        with pytest.raises(ValueError, match='min_fraction'):
            f.spectrum(min_fraction=min_fraction)


def test_formula_spectrum_fraction_non_zero() -> None:
    """Test Formula.spectrum with underflowing fractions."""
    f = Formula('H100')
    spectrum = f.spectrum(min_fraction=0)  # used to raise ZeroDivisionError
    fractions = [entry.fraction for entry in spectrum.values()]
    assert 0.0 < min(fractions) < 1e-100
    assert sum(fractions) == pytest.approx(1.0, abs=1e-10)
    assert spectrum.peak.massnumber == f.spectrum().peak.massnumber


@pytest.mark.parametrize('formula', ['', 'C2H5OH', '[12C][13C]C', 'SO4_2-'])
def test_dataframe(formula: str) -> None:
    """Test Composition.dataframe and Spectrum.dataframe methods."""
    pytest.importorskip('pandas')
    f = Formula(formula)

    composition = f.composition()
    df = composition.dataframe()
    assert df.index.name == 'Element'
    assert list(df.columns) == ['Count', 'Relative mass', 'Fraction']
    rows = df.reset_index().itertuples(index=False, name=None)
    assert tuple(rows) == composition.astuple()

    spectrum = f.spectrum(min_intensity=0.1)
    df = spectrum.dataframe()
    assert df.index.name == 'Mass number'
    assert list(df.columns) == [
        'Relative mass',
        'Fraction',
        'Intensity %',
        'm/z',
    ]
    rows = df.reset_index().itertuples(index=False, name=None)
    assert tuple(rows) == spectrum.astuple()


def test_formula_mul() -> None:
    """Test Formula multiplication."""
    formula = Formula('HO-') * 2
    assert formula.expanded == '[(HO)2]2-'
    assert (Formula('') * 2).expanded == ''

    f = Formula('H2O')
    assert f.__mul__(True) is NotImplemented  # noqa: FBT003
    with pytest.raises(TypeError):
        _ = f * True
    with pytest.raises(TypeError):
        _ = f * 2.0  # type: ignore[operator]
    with pytest.raises(ValueError):
        _ = f * 0
    with pytest.raises(ValueError):
        _ = f * -1


def test_formula_rmul() -> None:
    """Test Formula right multiplication."""
    formula = 2 * Formula('HO-')
    assert formula.expanded == '[(HO)2]2-'


def test_formula_add() -> None:
    """Test Formula addition."""
    formula = Formula('H2O') + Formula('HO-')
    assert formula.expanded == '[(H2O)(HO)]-'

    formula = Formula('H2O') + Formula('')
    assert formula.expanded == '(H2O)'

    total = sum([Formula('H2O'), Formula('HO-')])
    assert isinstance(total, Formula)
    assert total.expanded == '[(H2O)(HO)]-'
    assert sum([Formula('H2O'), Formula('HO-')], Formula()) == total
    assert sum([], Formula('H2O')).expanded == 'H2O'
    assert Formula('H2O').__radd__(1) is NotImplemented
    assert Formula('H2O').__radd__(False) is NotImplemented  # noqa: FBT003

    with pytest.raises(TypeError):
        Formula('H2O') + 'O'  # type: ignore[operator]
    with pytest.raises(TypeError):
        'O' + Formula('H2O')  # type: ignore[operator]
    assert Formula('H2O').__add__('O') is NotImplemented  # type: ignore[operator]


def test_formula_sub() -> None:
    """Test Formula subtraction."""
    formula = Formula('H2O') - Formula('O')
    assert formula.expanded == 'H2'

    formula = Formula('H2O') - Formula('H2O')
    assert formula.expanded == ''

    formula = Formula('H2O') - Formula('')
    assert formula.expanded == 'H2O'

    with pytest.raises(FormulaError, match='negative number'):
        Formula('H2O') - Formula('O2')
    with pytest.raises(FormulaError, match='element C not in H2O'):
        Formula('H2O') - Formula('C')
    with pytest.raises(FormulaError, match='element 2H not in H2O'):
        Formula('H2O') - Formula('D')

    with pytest.raises(TypeError):
        Formula('H2O') - 'O'  # type: ignore[operator]
    with pytest.raises(TypeError):
        'O' - Formula('H2O')  # type: ignore[operator]
    assert Formula('H2O').__sub__('O') is NotImplemented  # type: ignore[operator]


@pytest.mark.parametrize(
    ('formula', 'charge', 'mz'),
    [
        (Formula('[C8H10N4O2.H]+'), 1, 195.087652),
        (Formula('[C8H10N4O2.2H]2+'), 2, 98.047464),
        (Formula('C8H10N4O2') - Formula('H+'), -1, 193.073099),
    ],
    ids=['[M+H]+', '[M+2H]2+', '[M-H]-'],
)
def test_formula_adduct_mz(formula: Formula, charge: int, mz: float) -> None:
    """Test charge and monoisotopic m/z of adduct ions."""
    assert formula.charge == charge
    assert formula.isotope.mz == pytest.approx(mz, abs=1e-6)


def test_formula_eq() -> None:
    """Test Formula equality and hash."""
    assert Formula('HOH') == Formula('H2O')
    assert Formula('D2O') == Formula('[2H]2O')
    assert Formula('H2O') != Formula('D2O')
    assert Formula('OH-') != Formula('OH')
    assert Formula('H2O') != 'H2O'
    assert len({Formula('HOH'), Formula('H2O'), Formula('')}) == 2


@pytest.mark.parametrize(
    ('numbers', 'expected'),
    [
        ([], 1),
        ([4], 4),
        ([3, 6], 3),
        ([6, 7], 1),
        # multiple numbers
        ([12, 18, 24], 6),
        ([10, 15, 20, 25], 5),
        # all same numbers
        ([7, 7, 7], 7),
        # large numbers
        ([1000, 500], 500),
        ([999, 1001], 1),
        # powers of 2
        ([16, 32, 64], 16),
        ([8, 12, 16], 4),
        # GCD is a larger prime
        ([21, 35, 49], 7),
        ([22, 33, 44], 11),
        # mix of small and large
        ([2, 1000], 2),
        ([3, 300, 3000], 3),
        # more coprime cases
        ([13, 17], 1),
        ([25, 49], 1),
    ],
)
def test_gcd(numbers: list[int], expected: int) -> None:
    """Test gcd function."""
    assert gcd(numbers) == expected


@pytest.mark.parametrize(
    ('value', 'digits', 'expected'),
    [
        (0.0, 5, 3),
        (-0.12345678, 5, 2),
        (1.23456789, 5, 3),
        (12.3456789, 5, 2),
        (12345.6789, 5, 1),
    ],
)
def test_precision_digits(value: float, digits: int, expected: int) -> None:
    """Test precision_digits function."""
    assert precision_digits(value, digits) == expected


@pytest.mark.parametrize(
    ('value', 'charge', 'expected'),
    [
        (1.0, -2, 0.5),
        (1.0, 1, 1.0),
        (1.0, 0, 1.0),
    ],
)
def test_mass_charge_ratio(value: float, charge: int, expected: float) -> None:
    """Test mass_charge_ratio function."""
    assert mass_charge_ratio(value, charge) == expected


@pytest.mark.parametrize(
    ('formula', 'expected'),
    [
        ('Formula', ('Formula', 0)),
        ('Formula+', ('Formula', 1)),
        ('Formula+1', ('Formula', 1)),
        ('Formula++', ('Formula', 2)),
        ('[Formula]2+', ('Formula', 2)),
        ('Formula+2', ('Formula', 2)),
        ('[[Formula]]2-', ('[Formula]', -2)),
        ('[Formula]-2', ('Formula', -2)),
        ('[Formula]_2-', ('Formula', -2)),
        ('Formula_2-', ('Formula', -2)),
        ('Formula-2', ('Formula', -2)),
        ('Formula_+', ('Formula', 1)),
        ('Formula+-', ('Formula', 0)),
        ('Formul+a+', ('Formul+a', 1)),
        ('+H+', ('+H', 1)),
        ('[13C][12C]+', ('[13C][12C]', 1)),
        ('[13C][12C]2-', ('[13C][12C]', -2)),
        ('[2H]O[2H]_-', ('[2H]O[2H]', -1)),
    ],
)
def test_split_charge(formula: str, expected: tuple[str, int]) -> None:
    """Test split_charge function."""
    assert split_charge(formula) == expected


@pytest.mark.parametrize(
    ('formula', 'kwargs', 'expected'),
    [
        ('Valohp', {}, '(C5H8NO2)'),
        ('Valohp', {'parse_groups': False}, 'Valohp'),
        ('HLeu2OH', {}, 'H(C6H11NO)2OH'),
        ('D2O', {}, '[2H]2O'),
        ('PhNH2.HCl', {}, '(C6H5)NH2HCl'),
        ('PhNH2.HCl', {'parse_arithmetic': False}, '(C6H5)NH2.HCl'),
        ('CuSO4.5H2O', {}, 'CuSO4(H2O)5'),
        ('CuSO4+5*H2O', {}, 'CuSO4(H2O)5'),
        ('5*H2O', {}, '(H2O)5'),
        ('C2H2O+2H2O', {}, 'C2H2O(H2O)2'),
        ('O2+12C', {}, 'O2(C)12'),
        ('ATC', {}, '((C10H12N5O5P)(C9H12N3O6P)(C10H13N2O7P)H2O)'),
        ('AUC', {}, '((C10H12N5O6P)(C9H12N3O7P)(C9H11N2O8P)H2O)'),
        ('ssdna(AC)', {}, '((C10H12N5O5P)(C9H12N3O6P)H2O)'),
        ('peptide(GG)', {}, '((C2H3NO)2H2O)'),
        ('WQ', {}, '((C5H8N2O2)(C11H10N2O)H2O)'),
        ('WQ', {'parse_oligos': False}, 'WQ'),
        ('GG+', {}, '[((C10H12N5O6P)2H2O)]+'),
        ('WQ_2-', {}, '[((C5H8N2O2)(C11H10N2O)H2O)]2-'),
        ('AUC-', {}, '[((C10H12N5O6P)(C9H12N3O7P)(C9H11N2O8P)H2O)]-'),
        ('O: 0.26, 30Si: 0.74', {}, 'O2[30Si]3'),
        (
            'O: 0.26, 30Si: 0.74',
            {'parse_fractions': False},
            'O:0(,30Si:0)26()74',
        ),
    ],
)
def test_from_string(
    formula: str, kwargs: dict[str, Any], expected: str
) -> None:
    """Test from_string function."""
    assert from_string(formula, **kwargs) == expected


def test_from_string_error() -> None:
    """Test from_string function error."""
    with pytest.raises(TypeError):
        from_string(1)  # type: ignore[arg-type]


@pytest.mark.parametrize(
    ('formula', 'kwargs', 'expected'),
    [
        ({}, {}, ''),
        (
            {'C': {0: 4, 12: 2}},
            {
                'divisor': 2,
                'charge': 2,
                'fmt': (
                    '{}',
                    '{}<sub>{}</sub>',
                    '<sup>{}</sup>{}',
                    '<sup>{}</sup>{}<sub>{}</sub>',
                ),
            },
            '[C<sub>2</sub><sup>12</sup>C]+',
        ),
        (
            {'C': {0: 4, 12: 2}},
            {
                'charge': 2,
                'fmt': (
                    '{}',
                    '{}<sub>{}</sub>',
                    '<sup>{}</sup>{}',
                    '<sup>{}</sup>{}<sub>{}</sub>',
                ),
            },
            '[C<sub>4</sub><sup>12</sup>C<sub>2</sub>]2+',
        ),
    ],
)
def test_from_elements(
    formula: dict[str, dict[int, int]], kwargs: dict[str, Any], expected: str
) -> None:
    """Test from_elements function."""
    assert from_elements(formula, **kwargs) == expected


@pytest.mark.parametrize(
    ('formula', 'kwargs', 'expected'),
    [
        ({}, {}, ''),
        ({'H': 0.5}, {'maxcount': 2, 'precision': 1.0}, 'H'),
        ({'H': 0.112, 'O': 0.888}, {}, 'H2O'),
        ({'D': 0.2, 'O': 0.8}, {}, 'O[2H]2'),
        ({'[2H]': 0.2, 'O': 0.8}, {}, 'O[2H]2'),
        ({'H': 8.97, 'C': 59.39, 'O': 31.64}, {}, 'C5H9O2'),
        ({'O': 0.26, '30Si': 0.74}, {}, 'O2[30Si]3'),
        ({'C': 120.1074, 'H': 11.087351}, {'maxcount': 10}, 'C10H11'),
        # Hill order
        ({'Cl': 106.3581, 'C': 12.01074, 'H': 1.007941}, {}, 'CHCl3'),
        # aliases of same isotope are added
        ({'D': 0.1, '[2H]': 0.1, 'O': 0.8}, {}, 'O[2H]2'),
        # counts may exceed maxcount
        ({'C': 1201.074, 'H': 1.007941}, {'maxcount': 10}, 'C100H'),
        # best fit without tolerance
        ({'C': 12.01074, 'H': 1.007941 * 1.4}, {'maxcount': 1}, 'CH'),
    ],
)
def test_from_fractions(
    formula: dict[str, float], kwargs: dict[str, Any], expected: str
) -> None:
    """Test from_fractions function."""
    assert from_fractions(formula, **kwargs) == expected


@pytest.mark.parametrize(
    ('fractions', 'match'),
    [
        ({'[12O]': 1.0}, 'unknown isotope'),
        ({'O': 0.0, 'H': 1.0}, 'fractions must be positive'),
        ({'O': -0.1, 'H': 1.0}, 'fractions must be positive'),
        # issue #22
        ({'O': -0.2, '30Si': 1.2}, 'fractions must be positive'),
        ({'O': float('nan'), 'H': 1.0}, 'fractions must be positive'),
        ({'O': float('inf'), 'H': 1.0}, 'fractions must be positive'),
        ({'x': 0.5, 'O': 0.5}, 'invalid symbol'),
        ({'12': 0.5, 'O': 0.5}, 'invalid symbol'),
        ({'': 0.5, 'O': 0.5}, 'invalid symbol'),
        ({'[2H': 0.5, 'O': 0.5}, 'invalid symbol'),
        ({'2H]': 0.5, 'O': 0.5}, 'invalid symbol'),
        ({'Carbon': 0.5, 'O': 0.5}, 'unknown element'),
        ({'12Carbon': 0.5, 'O': 0.5}, 'unknown element'),
        ({'O': 'x', 'H': 0.5}, 'invalid fraction'),
    ],
)
def test_from_fractions_error(fractions: dict[str, Any], match: str) -> None:
    """Test from_fractions function errors."""
    with pytest.raises(FormulaError, match=match):
        from_fractions(fractions)


def test_from_fractions_tolerance() -> None:
    """Test from_fractions tolerance argument."""
    fractions = {'C': 12.01074, 'H': 1.007941 * 1.4}
    with pytest.raises(FormulaError, match='deviate'):
        from_fractions(fractions, maxcount=1, tolerance=0.1)
    assert from_fractions(fractions, maxcount=1, tolerance=0.5) == 'CH'
    assert from_fractions(fractions, tolerance=0.01) == 'C5H7'


def test_formula_fractions_duplicate_keys() -> None:
    """Test Formula with repeated elements in list of mass fractions."""
    assert Formula('O: 0.1, D: 0.1, [2H]: 0.1, O: 0.7').formula == '[2H]2O'


@pytest.mark.parametrize(
    ('sequence', 'groups', 'expected'),
    [
        ('A', {'A': 'B'}, '(B)'),
        ('AA', {'A': 'B'}, '(B)2'),
    ],
)
def test_from_sequence(
    sequence: str, groups: dict[str, str], expected: str
) -> None:
    """Test from_sequence function."""
    assert from_sequence(sequence, groups) == expected


def test_from_sequence_error() -> None:
    """Test from_sequence function error."""
    with pytest.raises(FormulaError, match='unknown sequence item') as exc:
        from_sequence('AAX', {'A': 'B'})
    assert exc.value.position == 2


@pytest.mark.parametrize(
    ('sequence', 'expected'),
    [
        ('GG', '((C2H3NO)2H2O)'),
        (
            'GPAVL IMCFY WHKRQ NEDST_2+',
            (
                '[((C3H5NO)(C3H5NOS)(C4H5NO3)(C5H7NO3)(C9H9NO)(C2H3NO)'
                '(C6H7N3O)(C6H11NO)(C6H12N2O)(C6H11NO)(C5H9NOS)(C4H6N2O2)'
                '(C5H7NO)(C5H8N2O2)(C6H12N4O)(C3H5NO2)(C4H7NO2)(C5H9NO)'
                '(C11H10N2O)(C9H9NO2)H2O)]2+'
            ),
        ),
    ],
)
def test_from_peptide(sequence: str, expected: str) -> None:
    """Test from_peptide function."""
    assert from_peptide(sequence) == expected


@pytest.mark.parametrize(
    ('sequence', 'dtype', 'expected'),
    [
        ('AC', 'ssdna', '((C10H12N5O5P)(C9H12N3O6P)H2O)'),
        ('AU', 'dsrna', '((C10H12N5O6P)2(C9H11N2O8P)2(H2O)2)'),
        (
            'ATC G',
            'dsdna',
            '((C10H12N5O5P)2(C9H12N3O6P)2(C10H12N5O6P)2(C10H13N2O7P)2(H2O)2)',
        ),
        (
            'AUC G_2+',
            'ssrna',
            '[((C10H12N5O6P)(C9H12N3O7P)(C10H12N5O7P)(C9H11N2O8P)H2O)]2+',
        ),
    ],
)
def test_from_oligo(sequence: str, dtype: str, expected: str) -> None:
    """Test from_oligo function."""
    assert from_oligo(sequence, dtype) == expected


def test_from_oligo_error() -> None:
    """Test from_oligo function error."""
    with pytest.raises(ValueError):
        from_oligo('AUC', 'trna')


@pytest.mark.parametrize(
    ('formula', 'expected'),
    [
        (('H', 'C', 'O'), ('C', 'H', 'O')),
        (('O', 'H'), ('H', 'O')),
        (('Na', 'Cl'), ('Cl', 'Na')),
    ],
)
def test_hill_sorted(
    formula: tuple[str, ...], expected: tuple[str, ...]
) -> None:
    """Test hill_sorted function."""
    assert tuple(hill_sorted(formula)) == expected


@pytest.mark.parametrize(
    ('args', 'expected'),
    [
        ((0,), 'Formula'),
        ((1,), '[Formula]+'),
        ((2,), '[Formula]2+'),
        ((-2, '_'), 'Formula_2-'),
    ],
)
def test_join_charge(args: tuple[Any, ...], expected: str) -> None:
    """Test join_charge function."""
    assert join_charge('Formula', *args) == expected


@pytest.mark.parametrize(
    ('args', 'expected'),
    [
        ((0,), '0'),
        ((1,), '+'),
        ((-1,), '-'),
        ((2,), '2+'),
        ((-2,), '2-'),
        ((0, '_'), '0'),
        ((1, '_'), '+'),
        ((-1, '_'), '-'),
        ((2, '_'), '_2+'),
        ((-2, '_'), '_2-'),
    ],
)
def test_format_charge(args: tuple[Any, ...], expected: str) -> None:
    """Test format_charge function."""
    assert format_charge(*args) == expected


@pytest.mark.parametrize(
    ('formula', 'mass', 'unit', 'expected'),
    [
        ('NaCl', 58.44, 'g', 0.999955),
        ('NaCl', 58.44, 'mg', 0.000999955),
        ('H2O', 18.015, 'mg', 0.0009999166),
        ('C6H12O6', 180.15, 'g', 0.999966),
        ('H2SO4', 98.07, 'kg', 999.915),
        ('HCl', 36.46, 'ug', 9.9998e-07),
    ],
)
def test_moles(
    formula: str, mass: float, unit: MassUnit, expected: float
) -> None:
    """Test Formula.moles method."""
    f = Formula(formula)
    result = f.moles(mass, unit)
    assert result == pytest.approx(expected, rel=1e-4)


@pytest.mark.parametrize(
    ('formula', 'moles', 'unit', 'expected'),
    [
        ('H2O', 1.0, 'g', 18.01528),
        ('H2O', 1.0, 'mg', 18015.28),
        ('NaCl', 0.5, 'g', 29.221335),
        ('C6H12O6', 2.0, 'g', 360.3132),
        ('H2SO4', 0.001, 'kg', 9.8078e-05),
        ('HCl', 1.0, 'ug', 3.646084e07),
    ],
)
def test_mass_from_moles(
    formula: str, moles: float, unit: MassUnit, expected: float
) -> None:
    """Test Formula.mass_from_moles method."""
    f = Formula(formula)
    result = f.mass_from_moles(moles, unit)
    assert result == pytest.approx(expected, rel=1e-4)


@pytest.mark.parametrize(
    ('formula', 'mass', 'volume', 'mass_unit', 'volume_unit', 'expected'),
    [
        ('NaCl', 58.44, 1.0, 'g', 'L', 0.999955),
        ('NaCl', 5.844, 100, 'g', 'mL', 0.999955),
        ('C6H12O6', 18.0, 100, 'g', 'mL', 0.999133),
        ('H2SO4', 98.07, 1.0, 'g', 'L', 0.999928),
        ('HCl', 36.46, 500, 'mg', 'mL', 0.002),
        ('NaCl', 58.44, 100, 'g', 'dL', 0.0999954),
    ],
)
def test_molarity(
    formula: str,
    mass: float,
    volume: float,
    mass_unit: MassUnit,
    volume_unit: VolumeUnit,
    expected: float,
) -> None:
    """Test Formula.molarity method."""
    f = Formula(formula)
    result = f.molarity(
        mass, volume, mass_unit=mass_unit, volume_unit=volume_unit
    )
    assert result == pytest.approx(expected, rel=1e-4)


@pytest.mark.parametrize(
    ('formula', 'molarity', 'volume', 'mass_unit', 'volume_unit', 'expected'),
    [
        ('NaCl', 1.0, 1.0, 'g', 'L', 58.44267),
        ('NaCl', 0.5, 250, 'g', 'mL', 7.305334),
        ('NaCl', 0.5, 250, 'mg', 'mL', 7305.334),
        ('C6H12O6', 1.0, 100, 'g', 'mL', 18.01566),
        ('H2SO4', 2.0, 1.0, 'g', 'L', 196.15464),
        ('HCl', 0.1, 500, 'mg', 'mL', 1822.926),
    ],
)
def test_mass_for_molarity(
    formula: str,
    molarity: float,
    volume: float,
    mass_unit: MassUnit,
    volume_unit: VolumeUnit,
    expected: float,
) -> None:
    """Test Formula.mass_for_molarity method."""
    f = Formula(formula)
    result = f.mass_for_molarity(
        molarity, volume, mass_unit=mass_unit, volume_unit=volume_unit
    )
    assert result == pytest.approx(expected, rel=1e-4)


def test_concentration_edge_cases() -> None:
    """Test edge cases for concentration methods."""
    # empty formula (mass=0) should raise ValueError
    empty = Formula('')

    with pytest.raises(ValueError, match='zero mass'):
        empty.moles(1.0)

    with pytest.raises(ValueError, match='zero mass'):
        empty.molarity(1.0, 1.0)

    with pytest.raises(ValueError, match='zero mass'):
        empty.ppm_to_molarity(1000)

    # zero or negative volume
    f = Formula('H2O')
    with pytest.raises(ValueError, match='volume must be positive'):
        f.molarity(18.0, 0.0)
    with pytest.raises(ValueError, match='volume must be positive'):
        f.molarity(18.0, -1.0)
    with pytest.raises(ValueError, match='volume must not be negative'):
        f.mass_for_molarity(1.0, -1.0)

    # zero or negative density
    with pytest.raises(ValueError, match='density must be positive'):
        f.molarity_to_ppm(1.0, density=0.0)
    with pytest.raises(ValueError, match='density must be positive'):
        f.ppm_to_molarity(1000, -1.0)

    # subtraction resulting in empty formula
    result = Formula('H2O') - Formula('H2O')
    assert result.mass == 0.0
    with pytest.raises(ValueError, match='zero mass'):
        result.moles(1.0)

    # unknown units
    with pytest.raises(ValueError, match='unknown unit'):
        f.moles(1.0, 'lb')  # type: ignore[arg-type]
    with pytest.raises(ValueError, match='unknown unit'):
        f.mass_from_moles(1.0, 'lb')  # type: ignore[arg-type]
    with pytest.raises(ValueError, match='unknown unit'):
        f.molarity(1.0, 1.0, volume_unit='gal')  # type: ignore[arg-type]
    with pytest.raises(ValueError, match='unknown unit'):
        f.mass_for_molarity(1.0, 1.0, mass_unit='lb')  # type: ignore[arg-type]

    # CODATA 2022 Dalton
    assert f.mass_from_moles(1.0, 'Da') == pytest.approx(
        f.mass / 1.66053906892e-24, rel=1e-12
    )


def test_from_fractions_edge_cases() -> None:
    """Test edge cases for from_fractions function."""
    # zero fractions
    with pytest.raises(FormulaError, match='fractions must be positive'):
        from_fractions({'H': 0.0, 'O': 0.0})

    # negative fractions that sum to zero
    with pytest.raises(FormulaError, match='fractions must be positive'):
        from_fractions({'H': -0.5, 'O': 0.5})


@pytest.mark.parametrize(
    ('formula', 'ppm', 'density', 'expected'),
    [
        ('NaCl', 58442.77, 1.0, 0.999955),
        ('NaCl', 1000, 1.0, 0.0171108),
        ('C6H12O6', 180156.6, 1.0, 0.999983),
        ('H2SO4', 98077.32, 1.0, 0.999928),
        ('NaCl', 58442.77, 2.0, 1.999910),  # different density
    ],
)
def test_ppm_to_molarity(
    formula: str, ppm: float, density: float, expected: float
) -> None:
    """Test Formula.ppm_to_molarity method."""
    f = Formula(formula)
    result = f.ppm_to_molarity(ppm, density)
    assert result == pytest.approx(expected, rel=1e-4)


@pytest.mark.parametrize(
    ('formula', 'molarity', 'density', 'expected'),
    [
        ('NaCl', 1.0, 1.0, 58442.67),
        ('NaCl', 0.5, 1.0, 29221.335),
        ('C6H12O6', 1.0, 1.0, 180156.6),
        ('H2SO4', 0.1, 1.0, 9807.732),
        ('NaCl', 1.0, 2.0, 29221.335),  # different density
    ],
)
def test_molarity_to_ppm(
    formula: str, molarity: float, density: float, expected: float
) -> None:
    """Test Formula.molarity_to_ppm method."""
    f = Formula(formula)
    result = f.molarity_to_ppm(molarity, density)
    assert result == pytest.approx(expected, rel=1e-4)


@pytest.mark.parametrize(
    ('density', 'density_unit'),
    [
        (1.2, 'g/mL'),
        (1.2, 'g/cm3'),
        (1.2, 'kg/L'),
        (1.2, 'kg/dm3'),
        (1200, 'g/L'),
        (1200, 'kg/m3'),
        (1200, 'mg/mL'),
    ],
)
def test_ppm_density_unit(density: float, density_unit: DensityUnit) -> None:
    """Test density_unit argument of ppm conversions."""
    f = Formula('NaCl')
    assert f.ppm_to_molarity(
        1000, density, density_unit=density_unit
    ) == pytest.approx(f.ppm_to_molarity(1000, 1.2))
    assert f.molarity_to_ppm(
        0.5, density, density_unit=density_unit
    ) == pytest.approx(f.molarity_to_ppm(0.5, 1.2))


def test_ppm_density_unit_errors() -> None:
    """Test density_unit errors of ppm conversions."""
    f = Formula('NaCl')
    with pytest.raises(ValueError, match='unknown unit'):
        f.ppm_to_molarity(1000, 1.0, density_unit='lb/gal')  # type: ignore[arg-type]
    with pytest.raises(ValueError, match='unknown unit'):
        f.molarity_to_ppm(1.0, 1.0, density_unit='lb/gal')  # type: ignore[arg-type]
    with pytest.raises(ValueError, match='density must be positive'):
        f.ppm_to_molarity(1000, 0.0, density_unit='g/L')


@pytest.mark.parametrize(
    ('alias', 'units'),
    [
        (molmass.MassUnit, molmass.molmass.MASS_UNIT),
        (molmass.VolumeUnit, molmass.molmass.VOLUME_UNIT),
        (molmass.DensityUnit, molmass.molmass.DENSITY_UNIT),
    ],
)
def test_unit_aliases(alias: type, units: tuple[str, ...]) -> None:
    """Test unit type aliases match conversion factor mappings."""
    assert typing.get_args(alias) == tuple(units)


@pytest.mark.parametrize(
    (
        'molarity',
        'volume',
        'final_volume',
        'final_molarity',
        'expected',
    ),
    [
        (1.0, 10, 100, None, (0.1, 100)),
        (1.0, 10, None, 0.1, (0.1, 100.0)),
        (12.0, 10, None, 1.0, (1.0, 120.0)),
        (2.0, 50, 200, None, (0.5, 200)),
        (0.5, 25, None, 0.1, (0.1, 125.0)),
    ],
)
def test_dilution(
    molarity: float,
    volume: float,
    final_volume: float | None,
    final_molarity: float | None,
    expected: tuple[float, float],
) -> None:
    """Test dilution function."""
    result = dilution(
        molarity,
        volume,
        final_volume=final_volume,
        final_molarity=final_molarity,
    )
    assert result[0] == pytest.approx(expected[0], rel=1e-4)
    assert result[1] == pytest.approx(expected[1], rel=1e-4)


def test_dilution_errors() -> None:
    """Test dilution function error handling."""
    # missing both parameters
    with pytest.raises(ValueError):
        dilution(1.0, 10)

    # providing both parameters
    with pytest.raises(ValueError):
        dilution(1.0, 10, final_volume=100, final_molarity=0.1)

    # zero final_molarity
    with pytest.raises(ValueError):
        dilution(1.0, 10, final_molarity=0.0)

    # zero final_volume
    with pytest.raises(ValueError):
        dilution(1.0, 10, final_volume=0.0)


def test_elements() -> None:
    """Test element properties."""
    for e in ELEMENTS:
        assert isinstance(e, Element)
        e.validate()
        eval(repr(e))  # noqa: S307

    carbon = ELEMENTS['C']
    assert {carbon: 1}[ELEMENTS[6]] == 1
    assert carbon == ELEMENTS[6]
    assert carbon != dataclasses.replace(carbon)

    custom = dataclasses.replace(carbon, number=200, symbol='Xx', name='Xx')
    assert custom.description == ''

    invalid = dataclasses.replace(carbon, isotopes={12: Isotope(13.0, 1, 13)})
    with pytest.raises(ValueError, match='isotope key'):
        invalid.validate()

    elements = Elements(
        ELEMENTS['H'], dataclasses.replace(ELEMENTS['H'], symbol='Q', name='Q')
    )
    assert len(elements) == 1
    assert 'Q' in elements
    assert 'H' not in elements
    assert 'Hydrogen' not in elements


def test_sqlite_script() -> None:
    """Test sqlite_script function."""
    con = sqlite3.connect(':memory:')
    try:
        con.executescript(sqlite_script())
        cur = con.cursor()
        assert cur.execute(
            'SELECT massnum, abundance FROM isotope WHERE element=6'
        ).fetchall() == [(12, 0.9893), (13, 0.0107)]
        assert cur.execute('SELECT COUNT(*) FROM isotope').fetchone()[0] == (
            sum(len(e.isotopes) for e in ELEMENTS)
        )
        assert sorted(
            cur.execute(
                'SELECT shell, subshell, count FROM eleconfig WHERE element=6'
            ).fetchall()
        ) == [(1, 's', 2), (2, 'p', 2), (2, 's', 2)]
        assert cur.execute(
            'SELECT energy FROM ionenergy WHERE element=1'
        ).fetchall() == [(13.5984,)]
        assert cur.execute(
            'SELECT tboil FROM element WHERE number=6'
        ).fetchone() == (5100.0,)
    finally:
        con.close()


def test_analyze() -> None:
    """Test analyze function."""
    result = analyze('C8H10N4O2', min_intensity=0.01)
    assert 'Formula: C8H10N4O2' in result
    assert 'Hill notation' not in result
    assert 'Empirical formula: C4H5N2O' in result
    assert 'O            2       31.99881     16.4780' in result
    assert 'Mass Distribution' in result
    assert '197      197.08721    0.050048     0.055681' in result

    result = analyze('H10N4O2C8', min_intensity=0.01, maxatoms=10)
    assert 'Formula: H10N4O2C8' in result
    assert 'Hill notation: C8H10N4O2' in result
    assert 'Empirical formula: C4H5N2O' in result
    assert 'Mass Distribution' not in result

    result = analyze('', debug=True)
    assert 'Nominal mass: 0' in result
    assert 'Average mass: 0.000000' in result

    result = analyze('Xy')
    assert 'Error: ' in result


def test_main(capsys: pytest.CaptureFixture[str]) -> None:
    """Test main function."""
    assert main(['C8H10N4O2', '-v']) == 0
    result = capsys.readouterr().out
    assert 'Formula: C8H10N4O2' in result
    assert 'Hill notation' not in result
    assert 'Empirical formula: C4H5N2O' in result
    assert 'O            2       31.99881     16.4780' in result
    assert 'Mass Distribution' in result
    assert '197      197.08721    0.050048     0.055681' in result

    assert main(['Xy']) == 0
    result = capsys.readouterr().out
    assert 'Error: unknown symbol' in result

    with pytest.raises(SystemExit) as excinfo:
        main(['--help'])
    assert excinfo.value.code == 0
    result = capsys.readouterr().out
    assert 'usage: molmass [options] formula' in result


def test_web_analyze(monkeypatch: pytest.MonkeyPatch) -> None:
    """Test web.analyze function."""
    result = web.analyze('C8H10N4O2')
    assert re.search(r'Mean of distribution</th><td>\d+\.\d{5}</td>', result)
    assert 'Mass Distribution' in result

    result = web.analyze('SO4_2-')
    assert '<th scope="col">m/z</th>' in result

    # single peak shows most abundant mass but no distribution table
    result = web.analyze('F')
    assert 'Most abundant mass' in result
    assert 'Mass Distribution' not in result

    result = web.analyze('G' * web.MAXLENGTH)
    assert 'Error' not in result
    result = web.analyze('G' * (web.MAXLENGTH + 1))
    assert 'Error: Formula too long' in result

    def raise_empty(*_args: Any, **_kwargs: Any) -> None:
        raise ValueError

    monkeypatch.setattr(molmass.molmass, 'Formula', raise_empty)
    assert 'Error: ValueError' in web.analyze('H2O')


def test_web_response() -> None:
    """Test web.response function."""
    url = 'http://127.0.0.1/\'"><script>'
    result = web.response({'q': '<b>H2O'}, url=url)
    assert '<script>' not in result
    assert '<b>H2O' not in result
    assert (
        'data-url="http://127.0.0.1/&#x27;&quot;&gt;&lt;script&gt;"' in result
    )
    assert 'Isotopic Composition' in web.response({'q': 'isotopes'}, url='/')
    assert 'Abundance %' in web.response({'q': 'isotopes'}, url='/')
    assert 'Chemical Groups' in web.response({'q': 'groups'}, url='/')
    assert 'Examples' in web.response({}, url='/')


def test_web_server() -> None:
    """Test web application served by http.server."""
    server = web.http_server('http://127.0.0.1:0/', {'q': 'H2O'})
    host, port = server.server_address[:2]
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    if isinstance(host, bytes):
        host = host.decode()
    url = f'http://{host}:{port}/'
    try:
        with urllib.request.urlopen(url, timeout=10) as resp:
            assert 'H<sub>2</sub>O' in resp.read().decode()
        with urllib.request.urlopen(  # noqa: S310
            url + '?q=CO2', timeout=10
        ) as resp:
            assert 'CO<sub>2</sub>' in resp.read().decode()
        with pytest.raises(urllib.error.HTTPError) as exc:
            urllib.request.urlopen(  # noqa: S310
                url + 'web.py?q=web.py', timeout=10
            )
        assert exc.value.code == 404
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=10)

    with pytest.raises(ValueError, match='invalid URL'):
        web.http_server('http://127.0.0.1/')


@pytest.mark.parametrize(
    ('formula', 'position'),
    [
        ('[Na+]', 3),
        ('[Fe+2]', 3),
        ('[Fe2+]', 4),
        ('[Fe+2]Cl2', 3),
        ('[SO4-2]', 4),
        ('(OH-)2', 3),
        ('{Fe+2}', 3),
        ('(Na+)', 3),
        ('[Na+H]', 3),
        ('[Fe+2Cl]', 3),
        ('[(H)+Na]2+', 4),
    ],
)
def test_issue20_charge_inside_brackets(formula: str, position: int) -> None:
    """Test signs inside brackets are rejected (issue #20)."""
    with pytest.raises(FormulaError, match='charge must follow') as exc:
        Formula(formula)
    assert exc.value.position == position


@pytest.mark.parametrize(
    ('formula', 'charge', 'atoms'),
    [
        ('[Na]+', 1, 1),
        ('[Fe]2+', 2, 1),
        ('[SO4]2-', -2, 5),
        ('Fe+2', 2, 1),
        ('[[13C][12C]]+', 1, 2),
        ('peptide(GG_2+)', 2, 17),
    ],
)
def test_issue20_charge_after_brackets(
    formula: str, charge: int, atoms: int
) -> None:
    """Test charges after complete formula are preserved (issue #20)."""
    f = Formula(formula)
    assert f.charge == charge
    assert f.atoms == atoms


if __name__ == '__main__':
    import sys
    import warnings

    # warnings.simplefilter('always')
    warnings.filterwarnings('ignore', category=ImportWarning)
    argv = sys.argv
    argv.append('--cov-report=html')
    argv.append('--cov=molmass')
    argv.append('--verbose')
    sys.exit(pytest.main(argv))
