"""Test for the base Dimension class."""
from copy import deepcopy

import csdmpy as cp
import numpy as np
import pytest
from mrsimulator.method import Method
from mrsimulator.method import SpectralDimension
from mrsimulator.method import SpectralEvent
from mrsimulator.method.frequency_contrib import FREQ_LIST_ALL
from mrsimulator.spin_system.isotope import Isotope
from mrsimulator.utils.error import MissingSpectralDimensionError
from pydantic.v1 import ValidationError

__author__ = "Deepansh J. Srivastava"
__email__ = "srivastava.89@osu.edu"

event_dictionary = {
    "fraction": 0.5,
    "freq_contrib": FREQ_LIST_ALL,
    "magnetic_flux_density": "9.6 T",
    "rotor_frequency": "0 kHz",
    "rotor_angle": "54.735 deg",
}
dimension_dictionary = {
    "count": 1024,
    "spectral_width": "100 Hz",
    "reference_offset": "0 GHz",
    "events": [event_dictionary, event_dictionary],
}


def basic_method_tests(the_method):
    assert the_method != "r"
    assert the_method.name == "test-1-d"
    the_method.name = "test worked"
    assert the_method.name == "test worked"

    assert the_method.description == "Test-1"
    the_method.description = "test worked again"
    assert the_method.description == "test worked again"

    # spectral width test
    assert the_method.channels == [Isotope(symbol="29Si")]
    the_method.channels = ["1H", "17O"]
    assert the_method.channels == [Isotope(symbol="1H"), Isotope(symbol="17O")]

    with pytest.raises(ValidationError, match=".*value is not a valid list.*"):
        the_method.channels = "6Li"

    dimension = SpectralDimension.parse_dict_with_units(dimension_dictionary)
    assert the_method.spectral_dimensions[0] == dimension

    the_method2 = deepcopy(the_method)
    the_method2.affine_matrix = [1]
    assert the_method2 != the_method

    # json()

    evt = [{"fraction": 0.5, "transition_queries": [{"ch1": {"P": [0]}}]}] * 2
    serialize = {
        "name": "test worked",
        "description": "test worked again",
        "channels": ["1H", "17O"],
        "magnetic_flux_density": "9.6 T",
        "rotor_frequency": "0.0 Hz",
        "rotor_angle": "0.9553059660790962 rad",
        "spectral_dimensions": [
            {
                "count": 1024,
                "spectral_width": "100.0 Hz",
                "events": evt,
            }
        ],
    }
    assert the_method.json() == serialize

    # json(units=False)
    assert the_method.json(units=False) == {
        "name": "test worked",
        "description": "test worked again",
        "channels": ["1H", "17O"],
        "magnetic_flux_density": 9.6,
        "rotor_frequency": 0,
        "rotor_angle": 0.9553059660790962,
        "spectral_dimensions": [
            {
                "count": 1024,
                "spectral_width": 100.0,
                "events": evt,
            }
        ],
    }


def test_method():
    # test-1 single dimension method

    # parse dict with units
    method_dictionary = {
        "name": "test-1-d",
        "description": "Test-1",
        "channels": ["29Si"],
        "magnetic_flux_density": "9.6 T",
        "rotor_frequency": "0 kHz",
        "rotor_angle": "54.735 deg",
        "spectral_dimensions": [dimension_dictionary],
    }
    the_method = Method.parse_dict_with_units(method_dictionary)
    basic_method_tests(the_method)

    # test-2 two dimensional two events method

    # parse dict with units
    method_dictionary = {
        "name": "test-1-d",
        "description": "Test-1",
        "channels": ["29Si"],
        "magnetic_flux_density": "9.6 T",
        "rotor_frequency": "0 kHz",
        "rotor_angle": "54.735 deg",
        "spectral_dimensions": [dimension_dictionary, dimension_dictionary],
    }
    the_method = Method.parse_dict_with_units(method_dictionary)

    # test experiment assignment
    assert the_method.experiment is None

    with pytest.raises(ValidationError, match="Unable to read the dataset."):
        the_method.experiment = "test"

    data = np.random.rand(100).reshape(10, 10)
    csdm_dataset = cp.as_csdm(data)

    csdm_dataset.x[0] *= cp.ScalarQuantity("Hz")
    csdm_dataset.x[1] *= cp.ScalarQuantity("Hz")

    the_method.experiment = csdm_dataset
    the_method.simulation = csdm_dataset
    assert isinstance(the_method.experiment, cp.CSDM)
    assert isinstance(the_method.simulation, cp.CSDM)

    csdm_dict = csdm_dataset.to_dict()
    the_method.experiment = csdm_dict
    assert isinstance(the_method.experiment, cp.CSDM)
    assert the_method.experiment == csdm_dataset

    the_method.simulation = csdm_dict
    assert isinstance(the_method.simulation, cp.CSDM)
    assert the_method.simulation == csdm_dataset

    # json()
    event_dictionary_ = {"fraction": 0.5, "transition_queries": [{"ch1": {"P": [0]}}]}
    dimension_dictionary_ = {
        "count": 1024,
        "spectral_width": "100.0 Hz",
        "events": [event_dictionary_, event_dictionary_],
    }
    method_dictionary_ = {
        "name": "test-1-d",
        "description": "Test-1",
        "channels": ["29Si"],
        "magnetic_flux_density": "9.6 T",
        "rotor_frequency": "0.0 Hz",
        "rotor_angle": "0.9553059660790962 rad",
        "spectral_dimensions": [dimension_dictionary_, dimension_dictionary_],
        "simulation": csdm_dataset.to_dict(),
        "experiment": csdm_dataset.to_dict(),
    }
    serialize = the_method.json()
    serialize["simulation"]["csdm"].pop("timestamp")
    assert serialize == method_dictionary_

    # json(units=False)
    event_dictionary_ = {"fraction": 0.5, "transition_queries": [{"ch1": {"P": [0]}}]}
    dimension_dictionary_ = {
        "count": 1024,
        "spectral_width": 100.0,
        "events": [event_dictionary_, event_dictionary_],
    }
    method_dictionary_ = {
        "name": "test-1-d",
        "description": "Test-1",
        "channels": ["29Si"],
        "magnetic_flux_density": 9.6,
        "rotor_frequency": 0,
        "rotor_angle": 0.9553059660790962,
        "spectral_dimensions": [dimension_dictionary_, dimension_dictionary_],
        "simulation": csdm_dataset.to_dict(),
        "experiment": csdm_dataset.to_dict(),
    }
    serialize = the_method.json(units=False)
    serialize["simulation"]["csdm"].pop("timestamp")
    assert serialize == method_dictionary_


def test_rotor_frequency():
    """Ensures only 1 non-zero finite spinning speed in method"""
    # Good method, should not throw error
    Method(
        channels=["1H"],
        spectral_dimensions=[
            SpectralDimension(
                events=[
                    SpectralEvent(fraction=0.5, rotor_frequency=123),
                    SpectralEvent(fraction=0.5, rotor_frequency=0),
                ]
            ),
            SpectralDimension(events=[SpectralEvent(rotor_frequency=np.inf)]),
        ],
    )

    # Bad method, should throw error for multiple finite speeds
    error = "Multi-event sideband-sideband correlation is not yet supported"
    for cls in [Method]:
        with pytest.raises(NotImplementedError, match=error):
            cls(
                channels=["1H"],
                spectral_dimensions=[
                    SpectralDimension(
                        events=[
                            SpectralEvent(fraction=0.5, rotor_frequency=123),
                            SpectralEvent(fraction=0.5, rotor_frequency=456),
                        ]
                    )
                ],
            )

    # Another acceptable method
    Method(
        channels=["1H"],
        spectral_dimensions=[
            SpectralDimension(
                events=[
                    SpectralEvent(fraction=0.5, rotor_frequency=123),
                    SpectralEvent(fraction=0.5, rotor_frequency=np.inf),
                ]
            ),
            SpectralDimension(
                events=[
                    SpectralEvent(fraction=0.5, rotor_frequency=0),
                    SpectralEvent(fraction=0.5, rotor_frequency=456),
                ]
            ),
        ],
    )

    with pytest.raises(NotImplementedError, match=error):
        # Both events should take 10000 Hz rotor_frequency
        Method(
            channels=["27Al"],
            rotor_frequency=10000,
            spectral_dimensions=[
                SpectralDimension(
                    events=[SpectralEvent(fraction=0.5), SpectralEvent(fraction=0.5)]
                )
            ],
        )


def test_rotor_freq_infinite():
    """Ensure an infinite rotor frequency is parsed to 1e12 float value"""
    foo = Method(
        channels=["1H"],
        rotor_frequency=np.inf,
        spectral_dimensions=[SpectralDimension(events=[SpectralEvent()])],
    )

    # Infinity parsed to 1e12 Hz
    assert foo.rotor_frequency == 1e12

    # Test serializing to JSON, then parsing back into Method
    foo_json = foo.json()

    assert foo_json["rotor_frequency"] == "1000000000000.0 Hz"

    foo_parsed = Method.parse_dict_with_units(foo_json)

    assert foo_parsed.rotor_frequency == 1e12
    assert foo == foo_parsed


def test_empty_spectral_dimensions():
    e = ".*Method requires at least one SpectralDimension, none found.*"
    with pytest.raises(MissingSpectralDimensionError, match=e):
        Method(channels=["1H"])

    e = ".*Mrsimulator currently supports a maximum of two spectral dimensions.*"
    with pytest.raises(NotImplementedError, match=e):
        Method(channels=["1H"], spectral_dimensions=[dimension_dictionary] * 3)


def test_impossible_transition_query_selects_no_transitions():
    """A query asking for more sites than the spin system has (DQ, P=[-1, -1], on a
    single site) must select no transitions instead of all transitions."""
    from mrsimulator import Site
    from mrsimulator import SpinSystem

    one_site = SpinSystem(sites=[Site(isotope="13C")])
    two_site = SpinSystem(sites=[Site(isotope="13C"), Site(isotope="13C")])

    def dq_method(queries):
        return Method(
            channels=["13C"],
            spectral_dimensions=[
                SpectralDimension(events=[SpectralEvent(transition_queries=queries)])
            ],
        )

    dq = [{"ch1": {"P": [-1, -1]}}]
    assert len(dq_method(dq).get_transition_pathways(one_site)) == 0
    assert len(dq_method(dq).get_transition_pathways(two_site)) == 1

    # an impossible query in a list of queries contributes nothing to the union
    sq_dq = [{"ch1": {"P": [-1]}}, {"ch1": {"P": [-1, -1]}}]
    pathways = dq_method(sq_dq).get_transition_pathways(one_site)
    assert len(pathways) == 1
    assert pathways[0][0].p == -1

    # impossible D query
    d_query = [{"ch1": {"P": [-1], "D": [0, 0]}}]
    assert len(dq_method(d_query).get_transition_pathways(one_site)) == 0


def test_method_does_not_modify_the_given_spectral_dimensions():
    """A SpectralDimension object given to two methods is not shared between them.
    Each method fills the event attributes from its own global attributes."""
    dim = SpectralDimension(
        events=[SpectralEvent(transition_queries=[{"ch1": {"P": [-1]}}])]
    )
    low = Method(channels=["1H"], magnetic_flux_density=4.7, spectral_dimensions=[dim])
    high = Method(
        channels=["1H"], magnetic_flux_density=11.7, spectral_dimensions=[dim]
    )
    assert dim.events[0].magnetic_flux_density is None
    assert low.spectral_dimensions[0].events[0].magnetic_flux_density == 4.7
    assert high.spectral_dimensions[0].events[0].magnetic_flux_density == 11.7


def test_method_json_with_array_simulation():
    """A method holding a simulation as a numpy array, from
    Simulator.run(pack_as_csdm=False), is serialized without the simulation."""
    from mrsimulator import Simulator
    from mrsimulator import Site
    from mrsimulator import SpinSystem

    method = Method(
        channels=["1H"],
        spectral_dimensions=[
            SpectralDimension(
                count=16,
                events=[SpectralEvent(transition_queries=[{"ch1": {"P": [-1]}}])],
            )
        ],
    )
    sys = SpinSystem(sites=[Site(isotope="1H")])
    sim = Simulator(spin_systems=[sys], methods=[method])
    sim.run(pack_as_csdm=False)
    assert isinstance(sim.methods[0].simulation, np.ndarray)
    assert "simulation" not in sim.methods[0].json()
    assert sim.json() is not None
