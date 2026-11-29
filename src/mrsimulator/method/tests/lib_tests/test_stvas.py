import numpy as np
import pytest
from mrsimulator.method.lib import ST1_VAS
from mrsimulator.method.lib import ST2_VAS
from mrsimulator.method.query import TransitionQuery
from mrsimulator.spin_system.isotope import Isotope

__author__ = "Deepansh J. Srivastava"
__email__ = "srivastava.89@osu.edu"

methods = [ST1_VAS, ST2_VAS]
names = ["ST1_VAS", "ST2_VAS"]


def sample_test_output(n):
    return {
        "magnetic_flux_density": "9.4 T",
        "rotor_angle": "0.9553166181245 rad",
        "rotor_frequency": "1000000000000.0 Hz",
        "spectral_dimensions": [
            {
                "count": 1024,
                "spectral_width": "50000.0 Hz",
                "events": [
                    {
                        "transition_queries": [
                            {"ch1": {"P": [-1], "D": [i]}} for i in [n, -n]
                        ]
                    }
                ],
            },
            {
                "count": 1024,
                "spectral_width": "50000.0 Hz",
                "events": [{"transition_queries": [{"ch1": {"P": [-1], "D": [0]}}]}],
            },
        ],
    }


def test_ST_VAS_rotor_freq():
    e = "`rotor_frequency=1e12 Hz` is fixed for all 2D named Methods,"
    isotope = ["87Rb", "27Al"]
    for iso, method in zip(isotope, methods):
        with pytest.raises(ValueError, match=f".*{e}.*"):
            method(channels=[iso], rotor_frequency=10, spectral_dimensions=[{}, {}])


def test_ST_VAS_affine():
    sites = ["87Rb", "27Al"]
    spins = [1.5, 2.5]
    k_ST_MAS = {
        3: {1.5: 24 / 27, 2.5: 21 / 72, 3.5: 84 / 135, 4.5: 165 / 216},
        5: {2.5: 132 / 72, 3.5: 69 / 135, 4.5: 12 / 216},
        7: {3.5: 324 / 135, 4.5: 243 / 216},
        9: {4.5: 600 / 216},
    }
    for j, method in enumerate(methods):
        for i, isotope in zip(spins[j:], sites[j:]):
            meth = method(channels=[isotope])
            k = k_ST_MAS[3 + 2 * j][i]
            assert meth.spectral_dimensions[0].events[0].fraction == 1
            assert meth.spectral_dimensions[1].events[0].fraction == 1
            assert np.allclose(meth.affine_matrix, [1 / (1 + k), k / (1 + k), 0, 1])


def test_ST1_VAS_general():
    """Inner satellite-transition variable-angle spinning method"""
    mth = ST1_VAS(
        channels=["87Rb"],
        magnetic_flux_density=11.7,  # in T
        spectral_dimensions=[
            {"count": 1024, "spectral_width": 3e4},
            {"count": 1024, "spectral_width": 2e4},
        ],
    )
    assert mth.name == "ST1_VAS"

    des = (
        "Simulate a P=-1 (ST) to P=-1 (CT) ST-CT variable-angle spinning "
        "correlation spectrum."
    )
    assert mth.description == des
    assert mth.spectral_dimensions[0].events[0].transition_queries == [
        TransitionQuery(ch1={"P": [-1], "D": [2]}),
        TransitionQuery(ch1={"P": [-1], "D": [-2]}),
    ]
    assert mth.spectral_dimensions[1].events[0].transition_queries == [
        TransitionQuery(ch1={"P": [-1], "D": [0]})
    ]
    assert ST1_VAS.parse_dict_with_units(mth.json()) == mth

    assert np.allclose(mth.affine_matrix, [0.52941176, 0.47058824, 0.0, 1.0])

    serialize = mth.json()
    _ = serialize.pop("affine_matrix")

    assert serialize == {
        "channels": ["87Rb"],
        "description": des,
        "magnetic_flux_density": "11.7 T",
        "name": "ST1_VAS",
        "rotor_angle": "0.9553166181245 rad",
        "rotor_frequency": "1000000000000.0 Hz",
        "spectral_dimensions": [
            {
                "count": 1024,
                "spectral_width": "30000.0 Hz",
                "events": [
                    {
                        "transition_queries": [
                            {"ch1": {"P": [-1], "D": [i]}} for i in [2, -2]
                        ]
                    }
                ],
            },
            {
                "count": 1024,
                "spectral_width": "20000.0 Hz",
                "events": [{"transition_queries": [{"ch1": {"P": [-1], "D": [0]}}]}],
            },
        ],
    }


def test_ST2_VAS_general():
    """Second to inner satellite-transition variable-angle spinning method"""
    mth = ST2_VAS(
        channels=["17O"],
        magnetic_flux_density=9.4,  # in T
        spectral_dimensions=[
            {"count": 1024, "spectral_width": 5e4},
            {"count": 1024, "spectral_width": 5e4},
        ],
    )
    assert mth.name == "ST2_VAS"

    des = (
        "Simulate a P=-1 (ST) to P=-1 (CT) ST-CT variable-angle spinning "
        "correlation spectrum."
    )
    assert mth.description == des
    assert mth.spectral_dimensions[0].events[0].transition_queries == [
        TransitionQuery(ch1={"P": [-1], "D": [4]}),
        TransitionQuery(ch1={"P": [-1], "D": [-4]}),
    ]
    assert mth.spectral_dimensions[1].events[0].transition_queries == [
        TransitionQuery(ch1={"P": [-1], "D": [0]})
    ]
    assert ST2_VAS.parse_dict_with_units(mth.json()) == mth

    assert np.allclose(mth.affine_matrix, [0.35294118, 0.64705882, 0.0, 1.0])

    serialize = mth.json()
    _ = serialize.pop("affine_matrix")

    assert serialize == {
        "channels": ["17O"],
        "description": des,
        "name": "ST2_VAS",
        **sample_test_output(4),
    }


def test_stvas_custom_isotopes():
    Isotope.register(symbol="custom", spin_multiplicity=4)  # spin of 3/2
    st1_vas = ST1_VAS(channels=["custom"])

    assert st1_vas.channels[0].spin == 1.5

    st1_vas_json = st1_vas.json()
    Isotope.custom_isotope_data = {}

    st1_vas_new = ST1_VAS.parse_dict_with_units(st1_vas_json)
    assert st1_vas == st1_vas_new


@pytest.mark.parametrize(
    "method_class, isotope",
    [
        (ST1_VAS, "87Rb"),
        (ST1_VAS, "27Al"),
        (ST1_VAS, "51V"),
        (ST1_VAS, "93Nb"),
        (ST2_VAS, "27Al"),
        (ST2_VAS, "51V"),
        (ST2_VAS, "59Co"),
        (ST2_VAS, "93Nb"),
    ],
)
def test_ST_VAS_isotropic_dimension_is_refocused(method_class, isotope):
    """The sheared satellite dimension is free of the second-order anisotropy for
    every spin. The sign of the satellite coherence follows the sign of the ratio of
    the fourth-rank second-order terms of the satellite and the central transitions,
    which is negative for ST2 of spin 7/2."""
    from mrsimulator import Simulator
    from mrsimulator import Site
    from mrsimulator import SpinSystem

    method = method_class(
        channels=[isotope],
        spectral_dimensions=[
            {"count": 512, "spectral_width": 2e4},
            {"count": 256, "spectral_width": 1e5},
        ],
    )
    site = Site(isotope=isotope, quadrupolar={"Cq": 6e6, "eta": 0.4})
    sim = Simulator(spin_systems=[SpinSystem(sites=[site])], methods=[method])
    sim.config.integration_density = 40
    sim.run()
    y = sim.methods[0].simulation.y[0].components[0].real
    projection = y.sum(axis=1)
    assert (projection > 1e-3 * projection.max()).sum() <= 3


def test_ST_VAS_spin_without_the_satellite_transition():
    """A clear error for a spin without the satellite transition."""
    with pytest.raises(ValueError, match=".*spin.*"):
        ST2_VAS(channels=["87Rb"])
    with pytest.raises(ValueError, match=".*spin.*"):
        ST1_VAS(channels=["13C"])


def _c4_c_core(mf, mi, spin):
    """The fourth-rank second-order quadrupolar spin transition function, c_4, as in
    STF_cL and STF_f of src/c_lib/include/frequency/spin_transition_functions.h."""
    f_value = 1.0 - 3.0 * spin * (spin + 1.0)
    f_value *= mf - mi
    f_value += 5.0 * (mf**3 - mi**3)
    f_value *= 0.316227766
    temp = (spin * (spin + 1.0) - 0.75) * (mf - mi)
    return -0.1434274331 * temp + -1.2850792082 * f_value


def test_fourth_rank_ratio_against_the_c_core():
    """The ratio which sets the sign of the satellite coherence, and the tabulated
    shear factors, follow from the c_4 spin transition function of the C core."""
    from mrsimulator.method.lib.stvas import _fourth_rank_ratio
    from mrsimulator.method.lib.stvas import shear_factor_ST_MAS

    for two_st, row in shear_factor_ST_MAS.items():
        st = two_st / 2
        for spin, k in row.items():
            # p = -1 coherences: |st - 1><st| satellite and |-1/2><1/2| central.
            ratio = _c4_c_core(st - 1, st, spin) / _c4_c_core(-0.5, 0.5, spin)
            assert np.allclose(_fourth_rank_ratio(spin, st), ratio, rtol=1e-8)
            assert np.allclose(abs(ratio), k, rtol=1e-8), (two_st, spin)

    # the second satellite of spin 7/2 has a negative ratio, as the outer satellites.
    assert np.allclose(_fourth_rank_ratio(3.5, 2.5), -23 / 45)
    assert _fourth_rank_ratio(2.5, 1.5) > 0
    assert _fourth_rank_ratio(1.5, 1.5) < 0
