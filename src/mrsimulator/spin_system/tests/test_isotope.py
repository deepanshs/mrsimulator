import numpy as np
import pytest
from mrsimulator.spin_system.isotope import get_isotope_dict
from mrsimulator.spin_system.isotope import Isotope

__author__ = "Deepansh Srivastava"
__email__ = "srivastava.89@osu.edu"


def test_isotope():
    silicon = Isotope(symbol="29Si")

    assert silicon.symbol == "29Si"
    assert silicon.atomic_number == 14
    assert silicon.gyromagnetic_ratio == -8.465499588373877
    assert silicon.natural_abundance == 4.683
    assert silicon.quadrupole_moment == 0.0
    assert silicon.spin == 0.5
    assert silicon.efg_to_Cq == 0
    assert np.allclose(silicon.larmor_freq(B0=11.75), 99.46962016339306e6)
    silicon_ref_freq = 99.3895867929281e6
    assert np.allclose(silicon.B0_to_ref_freq(B0=11.75), silicon_ref_freq)
    assert np.allclose(silicon.ref_freq_to_B0(ref_freq=silicon_ref_freq), 11.75)

    proton = Isotope(symbol="1H")
    assert proton.atomic_number == 1
    assert proton.gyromagnetic_ratio == 42.57747920984721
    assert proton.natural_abundance == 99.985
    assert proton.quadrupole_moment == 0.0
    assert proton.spin == 0.5
    assert silicon.efg_to_Cq == 0
    assert np.allclose(proton.larmor_freq(B0=9.40), -400.2283045725638e6)
    proton_ref_freq = 400.21604182989006e6
    assert np.allclose(proton.B0_to_ref_freq(B0=9.40), proton_ref_freq)
    assert np.allclose(proton.ref_freq_to_B0(ref_freq=proton_ref_freq), 9.40)

    americium = Isotope(symbol="243Am")
    assert americium.atomic_number == 95
    assert americium.reference.ratio == 10.956895712592464
    assert np.allclose(americium.B0_to_ref_freq(B0=11.75), 54.81406791045811e6)

    nitrogen = Isotope(symbol="14N")
    assert nitrogen.atomic_number == 7
    assert nitrogen.gyromagnetic_ratio == 3.0777058647746447
    assert nitrogen.natural_abundance == 99.634
    assert nitrogen.quadrupole_moment == 0.0193
    assert nitrogen.spin == 1
    assert nitrogen.efg_to_Cq == 4534820.208433115
    assert np.allclose(nitrogen.larmor_freq(B0=18.79), -57.830093199115574e6)
    nitrogen_ref_freq = 57.81099284148487e6
    assert np.allclose(nitrogen.B0_to_ref_freq(B0=18.79), nitrogen_ref_freq)
    assert np.allclose(nitrogen.ref_freq_to_B0(ref_freq=nitrogen_ref_freq), 18.79)

    error = "Isotope symbol `x` not recognized."
    with pytest.raises(Exception, match=error):
        Isotope(symbol="x")

    error = "Isotope symbol `14F` not recognized."
    with pytest.raises(Exception, match=error):
        Isotope(symbol="14F")

    assert nitrogen.json() == "14N"


def test_custom_isotope():
    Isotope.register(
        symbol="custom",
        spin_multiplicity=4,
        gyromagnetic_ratio=-12.3,
        quadrupole_moment=0.1,
        natural_abundance=50,
    )
    custom = Isotope(symbol="custom")

    assert isinstance(custom, Isotope)
    assert custom.symbol == "custom"
    assert custom.spin == 1.5
    assert custom.spin_multiplicity == 4
    assert custom.gyromagnetic_ratio == -12.3
    assert custom.quadrupole_moment == 0.1
    assert custom.natural_abundance == 50

    # Instantiating Isotope from just string
    custom_from_string = Isotope(symbol="custom")

    assert custom == custom_from_string

    assert custom.json() == {
        "symbol": "custom",
        "spin_multiplicity": 4,
        "gyromagnetic_ratio": -12.3,
        "quadrupole_moment": 0.1,
        "natural_abundance": 50,
        "atomic_number": 0,
    }


def test_copy_from():
    error = "`1H` is an immutable registry symbol. Use a different symbol."
    with pytest.raises(Exception, match=error):
        Isotope.register(symbol="1H", gyromagnetic_ratio=20)

    error = "Cannot copy from unrecognized isotope symbol `unknown`"
    with pytest.raises(Exception, match=error):
        Isotope.register(symbol="foo", copy_from="unknown", gyromagnetic_ratio=20)

    Isotope.register(symbol="1H-a", copy_from="1H")
    proton = Isotope(symbol="1H")
    custom_proton = Isotope(symbol="1H-a")

    assert custom_proton.symbol == "1H-a"
    assert custom_proton.spin == proton.spin
    assert custom_proton.spin_multiplicity == proton.spin_multiplicity
    assert custom_proton.gyromagnetic_ratio == proton.gyromagnetic_ratio
    assert custom_proton.quadrupole_moment == proton.quadrupole_moment
    assert custom_proton.natural_abundance == proton.natural_abundance


def test_parse():
    check_iso = Isotope(symbol="custom")

    # Parse an Isotope object, should just return
    iso = Isotope.parse(check_iso)
    assert iso == check_iso

    # Parse in a string
    iso = Isotope.parse("custom")
    assert iso == check_iso

    # Parse in a known dictionary, no overwriting known items
    iso = Isotope.parse({"symbol": "1H"})
    assert iso == Isotope(symbol="1H")

    iso = Isotope.parse(
        {"symbol": "custom", "spin_multiplicity": 4, "gyromagnetic_ratio": -12.3}
    )
    assert iso == check_iso

    # Parse in a dictionary where values for a custom isotope are updated
    iso = Isotope.parse(
        {"symbol": "custom", "spin_multiplicity": 5, "gyromagnetic_ratio": 24.6}
    )
    assert iso.symbol == "custom"
    assert iso.spin == 2  # Value has been updated
    assert iso.spin_multiplicity == 5  # Value has been updated
    assert iso.gyromagnetic_ratio == 24.6  # Value has been updated
    assert iso.quadrupole_moment == 0  # default
    assert iso.natural_abundance == 100  # default

    error = "Cannot parse type <class 'int'> into an Isotope"
    # Too small of integer
    with pytest.raises(Exception, match=error):
        Isotope.parse(123)


def test_validate_isotope_kwargs():
    error = "Isotope spin_multiplicity value must an integer value greater than one."
    # Too small of integer
    with pytest.raises(Exception, match=error):
        Isotope.register(symbol="foo", spin_multiplicity=1)
    # Not an integer
    with pytest.raises(Exception, match=error):
        Isotope.register(symbol="foo", spin_multiplicity=0.2)

    # Natural abundance out of range
    error = "Abundance must be between 0 and 100, inclusive."
    with pytest.raises(Exception, match=error):
        Isotope.register(symbol="foo", natural_abundance=123)
    with pytest.raises(Exception, match=error):
        Isotope.register(symbol="foo", natural_abundance=-10)

    # Atomic number not an integer
    error = "Atomic number must be an integer value."
    with pytest.raises(Exception, match=error):
        Isotope.register(symbol="foo", atomic_number=1.2)


def test_get_isotope_dict():
    error = "Isotope symbol `unknown` not recognized."
    with pytest.raises(Exception, match=error):
        get_isotope_dict(isotope_symbol="unknown")


def test_reference_ratio_positive_for_negative_gamma_without_reference():
    """Isotopes with gamma < 0 and no reference entry must have a positive reference
    ratio, otherwise the isotropic shift and ppm axis are mirrored."""
    for symbol in ["235U", "101Ru", "157Gd"]:
        isotope = Isotope(symbol=symbol)
        assert isotope.gyromagnetic_ratio < 0
        assert isotope.reference.ratio > 0
        assert np.allclose(isotope.ref_larmor_ratio, 1.0)

    Isotope.register(symbol="neg-gamma-no-ref", gyromagnetic_ratio=-12.3)
    isotope = Isotope(symbol="neg-gamma-no-ref")
    assert isotope.reference.ratio > 0
    assert np.allclose(isotope.ref_larmor_ratio, 1.0)
    expected = Isotope(symbol="neg-gamma-no-ref").ref_larmor_ratio
    assert isotope.ref_larmor_ratio == expected


def test_register_copy_from_does_not_mutate_source():
    """Registering a custom isotope with copy_from must not modify the source."""
    gamma_1H = Isotope(symbol="1H").gyromagnetic_ratio
    keys_1H = set(get_isotope_dict("1H").keys())

    Isotope.register(symbol="1H-copy-test", copy_from="1H", gyromagnetic_ratio=10.0)

    assert Isotope(symbol="1H").gyromagnetic_ratio == gamma_1H
    assert Isotope(symbol="1H-copy-test").gyromagnetic_ratio == 10.0
    assert set(get_isotope_dict("1H").keys()) == keys_1H


def test_zero_gyromagnetic_ratio_error():
    """An isotope with zero gyromagnetic ratio raises a clear error instead of a
    ZeroDivisionError when its reference ratio is needed."""
    Isotope.register(symbol="zero-gamma-test", spin_multiplicity=4)
    with pytest.raises(ValueError, match=".*gyromagnetic ratio.*"):
        _ = Isotope(symbol="zero-gamma-test").ref_larmor_ratio


def test_195Pt_reference():
    """The Na2PtCl6 reference belongs to 195Pt, not 185Pt."""
    pt = Isotope(symbol="195Pt")
    assert pt.reference.compound == "Na2PtCl6"
    assert np.allclose(pt.reference.ratio, 21.496784)
    assert np.allclose(pt.ref_larmor_ratio, 1.0, atol=2e-2)
    assert Isotope(symbol="185Pt").reference.compound == ""
    assert np.allclose(Isotope(symbol="185Pt").ref_larmor_ratio, 1.0)


def test_zero_gyromagnetic_ratio_ref_freq_to_B0():
    """ref_freq_to_B0 of an isotope with zero gyromagnetic ratio raises the same clear
    error as ref_larmor_ratio."""
    Isotope.register(symbol="zero-gamma-test-2", spin_multiplicity=4)
    with pytest.raises(ValueError, match=".*gyromagnetic ratio.*"):
        Isotope(symbol="zero-gamma-test-2").ref_freq_to_B0(400e6)


def test_3H_reference_ratio():
    """The reference frequency ratio of 3H is 106.663974 (IUPAC 2001), consistent with
    the ratio of the gyromagnetic ratios of 3H and 1H."""
    h3 = Isotope(symbol="3H")
    assert np.allclose(h3.reference.ratio, 106.663974)
    gamma_ratio = 100 * h3.gyromagnetic_ratio / Isotope(symbol="1H").gyromagnetic_ratio
    assert np.allclose(h3.reference.ratio, gamma_ratio, rtol=1e-5)
    assert np.allclose(h3.ref_larmor_ratio, Isotope(symbol="1H").ref_larmor_ratio)


def test_register_copy_from_copies_the_reference():
    """A custom isotope copied from an isotope has the reference of that isotope."""
    Isotope.register(symbol="29Si-copy-ref", copy_from="29Si")
    copy, parent = Isotope(symbol="29Si-copy-ref"), Isotope(symbol="29Si")
    assert copy.reference.ratio == parent.reference.ratio
    assert copy.B0_to_ref_freq(9.4) == parent.B0_to_ref_freq(9.4)

    # a different gyromagnetic ratio has no tabulated reference
    Isotope.register(symbol="29Si-copy-gamma", copy_from="29Si", gyromagnetic_ratio=3.0)
    assert np.allclose(Isotope(symbol="29Si-copy-gamma").ref_larmor_ratio, 1.0)


def test_register_copy_from_reference_survives_serialization():
    """The reference of an isotope copied from an isotope is kept on a json round
    trip, which registers the isotope again from its attributes."""
    Isotope.register(symbol="27Al-copy-json", copy_from="27Al")
    copy, parent = Isotope(symbol="27Al-copy-json"), Isotope(symbol="27Al")
    assert copy.reference.ratio == parent.reference.ratio

    copy = Isotope.parse(copy.json())
    assert copy.reference.ratio == parent.reference.ratio
    assert copy.B0_to_ref_freq(9.4) == parent.B0_to_ref_freq(9.4)


def test_register_unknown_attribute():
    """An unknown isotope attribute raises an error instead of being ignored."""
    with pytest.raises(ValueError, match=".*spin.*"):
        Isotope.register(symbol="unknown-attr-test", spin=1.5)
