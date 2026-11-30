import csdmpy as cp
import mrsimulator.signal_processor as sp
import numpy as np
from lmfit import Parameters
from mrsimulator import Simulator
from mrsimulator.models.utils import LineShapeKernel

__author__ = ["Maxwell C Venetos", "Deepansh Srivastava"]
__email__ = ["maxvenetos@gmail.com", "srivastava.89@osu.edu"]


START = "sys_"
ENCODING_PAIRS = [
    ["spin_systems[", START],
    ["].abundance", "_abundance"],
    # site
    ["].sites[", "_site_"],
    ["].isotropic_chemical_shift", "_isotropic_chemical_shift"],
    ["].shielding_symmetric.", "_shielding_symmetric_"],
    ["].shielding_antisymmetric.", "_shielding_antisymmetric_"],
    ["].quadrupolar.", "_quadrupolar_"],
    # coupling
    ["].couplings[", "_coupling_"],
    ["].isotropic_j", "_isotropic_j"],
    ["].j_symmetric.", "_j_symmetric_"],
    ["].j_antisymmetric.", "_j_antisymmetric_"],
    ["].dipolar.", "_dipolar_"],
]

DECODING_PAIRS = [
    ["spin_systems.", "sys_"],
    [".abundance", "_abundance"],
    # site
    [".sites.", "_site_"],
    [".isotropic_chemical_shift", "_isotropic_chemical_shift"],
    [".shielding_symmetric.", "_shielding_symmetric_"],
    [".shielding_antisymmetric.", "_shielding_antisymmetric_"],
    [".quadrupolar.", "_quadrupolar_"],
    # coupling
    [".couplings.", "_coupling_"],
    [".isotropic_j", "_isotropic_j"],
    [".j_symmetric.", "_j_symmetric_"],
    [".j_antisymmetric.", "_j_antisymmetric_"],
    [".dipolar.", "_dipolar_"],
]

EXCLUDE = [
    "property_units",
    "isotope",
    "name",
    "label",
    "description",
    "transition_pathways",
]

POST_SIM_DICT = {
    "Gaussian": {"FWHM": "FWHM"},
    "Exponential": {"FWHM": "FWHM"},
    "Scale": {"factor": "factor"},
    "ConstantOffset": {"offset": "offset"},
    "Linear": {"amplitude": "amplitude", "offset": "offset"},
}


def _is_fit_operation(operation) -> bool:
    """Return True if the signal processor operation holds fit parameters. The affine
    Scale of a dimension shares its class name with the amplitude Scale, and is not a
    fit parameter."""
    if isinstance(operation, sp.affine.AffineTransformation):
        return False
    return operation.__class__.__name__ in POST_SIM_DICT


def _str_encode(my_string):
    """LMFIT Parameters class does not allow for names to include special characters.
    This function replaces '[', ']', and '.' to '_' to comply with LMFIT rules.

    Args:
        my_string: A string object

    Returns:
        String object.
    """
    for item in ENCODING_PAIRS:
        my_string = my_string.replace(*item)
    return my_string


def _str_decode(my_string):
    """Parse the string for objects and indexes and return a list.

    Args:
        my_string: A string object

    Returns:
        List of strings with strings representing mrsimulator objects and indexes.

    Example:
        >>> string = 'sys_0_site_0_isotropic_chemical_shift'
        >>> _str_decode(string)
        ['spin_systems', '0', 'sites', '0', 'isotropic_chemical_shift']

        >>> string = 'sys_10_abundance'
        >>> _str_decode(string)
        ['spin_systems', '10', 'abundance']
    """
    for item in DECODING_PAIRS:
        my_string = my_string.replace(*item[::-1])
    my_string = my_string.split(".")
    return my_string


def _list_of_dictionaries(my_list):
    """Helper function for traverse_dictionaries function which will return a list of
    dictionaries.

    Args:
        my_list: A list object

    Returns:
        List Object.
    """
    return [item.dict() for item in my_list]


def _traverse_dictionaries(instance, parent="spin_systems"):
    """Parses through the instance object contained within the parent object and return
    a list of attributes that are populated.

    Args:
        instance: An instance object from the parent object.
        parent: a string object used to create the addresses of the SpinSystem
            attributes.

    Returns:
        List Object.
    """
    if isinstance(instance, list):
        return [
            value
            for i, obj in enumerate(instance)
            for value in _traverse_dictionaries(obj, _str_encode(f"{parent}[{i}]"))
        ]

    if isinstance(instance, dict):
        return [
            item
            for key, value in instance.items()
            if key not in EXCLUDE and value is not None
            for item in (
                _traverse_dictionaries(value, _str_encode(f"{parent}.{key}"))
                if isinstance(value, (dict, list))
                else [_str_encode(f"{parent}.{key}")]
            )
        ]

    return []


def _make_params_single_processor(params, process, index):
    """Creates an LMFIT Parameters object for SignalProcessor operations involved in
    spectrum fitting.

    Args:
        params: LMFIT parameters object.
        process: SignalProcessor object at index *index*.
        int index: List index of the SignalProcessor object.

    Returns:
        Parameters object.
    """
    _ = [
        params.add(
            name=f"SP_{index}_operation_{i}_{operation.__class__.__name__}_{attr}",
            value=getattr(operation, attr),
        )
        for i, operation in enumerate(process.operations)
        if _is_fit_operation(operation)
        for attr in POST_SIM_DICT[operation.__class__.__name__]
    ]


def make_signal_processor_params(processors: list):
    """Parse the list of SignalProcessor objects for a list of LMFIT parameters.

    Args:
        processors: List of SignalProcessor objects. The order of the list must match
            the order of the methods in the Simulator object.
    """
    processors = (
        list(processors) if isinstance(processors, (list, tuple)) else [processors]
    )

    correct_type = all([isinstance(obj, sp.SignalProcessor) for obj in processors])
    if not correct_type:
        raise ValueError("Expecting a list of `SignalProcessor` objects.")

    params = Parameters()
    _ = [
        _make_params_single_processor(params, proc, i)
        for i, proc in enumerate(processors)
    ]
    return params


def _get_simulator_object_value(sim, string):
    """Parse the string representing the Simulator object dictionary tree format, and
    return its value.

    Args:
        sim: The simulator object.
        string: A string representing the Simulator object dictionary tree format.

    Returns:
        Float. The value of the object.

    Example:
        >>> site = Site(isotropic_chemical_shift=-431)
        >>> sys = SpinSystem(sites=[site], abundance=23)
        >>> sim = Simulator()
        >>> sim.spin_systems.append(sys)

        >>> string = 'sys_0_site_0_isotropic_chemical_shift'
        >>> _get_simulator_object_value(sim, string)
        -431.0

        >>> string = 'sys_0_abundance'
        >>> _get_simulator_object_value(sim, string)
        23.0
    """
    string = _str_decode(string)
    obj = sim
    for attr in string:
        obj = obj[int(attr)] if attr.isnumeric() else getattr(obj, attr)
    return obj


def make_simulator_params(
    sim: Simulator = Simulator(), spin_system_models: list = [], include={}
):
    """Parse the Simulator object for a list of LMFIT parameters.

    Args:
        Simulator sim: Simulator object.
    """
    params = Parameters()
    if not isinstance(sim, Simulator):
        raise ValueError(f"Expecting a `Simulator` object, found {type(sim).__name__}.")

    temp_list = _traverse_dictionaries(_list_of_dictionaries(sim.spin_systems))

    # get total abundance scaling factor
    sys_length = len(sim.spin_systems)
    sys_model_length = len(spin_system_models)
    total_abundance = 0.0
    total_abundance += sum(sys.abundance for sys in sim.spin_systems)
    total_abundance += sum(sys.abundance for sys in spin_system_models)
    abundance_scale = 100.0 / total_abundance

    # expression for the last abundance, including the distribution model abundances.
    if sys_length > 0:
        last_abundance = f"{sys_length - 1}_abundance"
        terms = [f"{START}{i}_abundance" for i in range(sys_length - 1)]
        terms += [
            f"{model.model_name}_{i}_abundance"
            for i, model in enumerate(spin_system_models)
        ]
        expression = "-".join(terms)
        expression = "100" if expression == "" else f"100-{expression}"

    skip_last = sys_length > 0
    if sys_model_length > 0:
        param_dist = make_distribution_params(
            spin_system_models, norm=abundance_scale, skip_last=skip_last
        )
        _ = params.update(param_dist)

    for items in temp_list:
        value = _get_simulator_object_value(sim, items)
        if "_eta" in items:
            params.add(name=items, value=value, min=0, max=1)

        # last_abundance should come before abundance
        elif last_abundance in items:
            params.add(name=items, value=value, min=0, max=100, expr=expression)

        elif "abundance" in items:
            params.add(name=items, value=value * abundance_scale, min=0, max=100)
        else:
            params.add(name=items, value=value)

    get_simulator_method_parameters(params, sim, include)
    return params


def get_simulator_method_parameters(params: Parameters, sim: Simulator, include={}):
    """LMFIT parameters for the method attribute in `include`

    Args:
        Parameters params: LMFIT parameters object.
        Simulator sim: Simulator object.
        set include: Set of method attributes to include.
    """
    if "rotor_frequency" in include:
        # the rotor frequencies of the named methods, by the index of the method in
        # the simulator.
        values = {
            i: [
                ev.rotor_frequency
                for sp in mth.spectral_dimensions
                for ev in sp.events
                if ev.rotor_frequency != 1e12
            ]
            for i, mth in enumerate(sim.methods)
            if mth._named_method
        }

        # a static method (zero rotor frequency) has no rotor frequency to fit.
        _ = [
            params.add(
                name=f"mth_{i}_rotor_frequency",
                value=val[0],
                min=max(val[0] - 100, 0),
                max=val[0] + 100,
            )
            for i, val in values.items()
            if val != [] and val[0] != 0
        ]

    return params


def make_LMFIT_parameters(*args, **kwargs):
    """An alias of `make_LMFIT_params` function."""
    return make_LMFIT_params(*args, **kwargs)


def make_LMFIT_params(
    sim: Simulator = Simulator(),
    processors: list = None,
    spin_system_models: list = [],
    include={},
):
    r"""Parse the Simulator and PostSimulator objects for a list of LMFIT parameters.

    Args:
        Simulator sim: Simulator object.
        list processors: List of SignalProcessor objects. The order must match the order
            of methods within the simulator object.
        set include: Set of keywords from the method object to include as a fitting
            parameter. Default is {}.

    The parameter name associated with the spin system within the Simulator object is
    generated using the following nomenclature- *sys_i_site_j_attribute1_attribute2*
    for attribute with signature ``sim.spin_systems[i].sites[j].attribute1.attribute2``

    Here, *sys_i* refers to the spin system at index *i*, *site_j* refers to the site at
    index *j* within the :math:i^\text{th} spin system, and *attribute1* and
    *attribute2* are the site attributes.

    **For examples:**

    ``sim.spin_systems[1].sites[0].isotropic_chemical_shift`` parametrizes to
    *sys_1_site_0_isotropic_chemical_shift* while
    ``sim.spin_systems[0].sites[1].quadrupolar.Cq`` to *sys_0_site_1_quadrupolar_Cq*.

    Returns:
        LMFIT Parameters object.
    """
    params = Parameters()
    params.update(
        make_simulator_params(
            sim=sim, spin_system_models=spin_system_models, include=include
        )
    )

    proc = make_signal_processor_params(processors) if processors is not None else None
    _ = params.update(proc) if proc is not None else None

    return params


def _update_simulator_from_LMFIT_params(params, sim: Simulator):
    """Parse the string representing the Simulator object dictionary tree format, and
    set its value to the input.

    Args:
        sim: The simulator object.
        string: A string representing the Simulator object dictionary tree format.
        value: The value to assign.

    Example:
        if params['sys_i_site_j_isotropic_chemical_shift'].value = 120
        the function sets, sim.spin_systems[i].sites[j].isotropic_chemical_shift = 120.0
    """

    def set_sys_value(obj, key, value):
        ids = _str_decode(key)
        for attr in ids[:-1]:
            obj = obj[int(attr)] if attr.isnumeric() else obj.__dict__[attr]
        obj.__dict__[ids[-1]] = value

    def set_mth_value(obj, key, value):
        index = int(key.split("_")[1])
        _ = [
            setattr(sp.events[0], "rotor_frequency", value)
            for sp in obj.__dict__["methods"][index].spectral_dimensions
            if sp.events[0].rotor_frequency != 1e12
        ]

    values = params.valuesdict()
    _ = [set_sys_value(sim, k, v) for k, v in values.items() if "sys_" in k]
    _ = [set_mth_value(sim, k, v) for k, v in values.items() if "mth_" in k]


def _update_processors_from_LMFIT_params(params, processors: list):
    """Updates SignalProcessor operation arguments from an LMFIT Parameters object.

    Args:
        params: LMFIT Parameters object.
        processors: list of SignalProcessor objects.

    Example:
        if params['SP_i_operations_j_Scale_factor'].value = 10
        the function sets, processors[i].operations[j].Scale.factor = 10.0
    """

    def set_value(obj, key, value):
        ids = key.split("_")
        # The signal processor index, operation indexes, and function argument
        sp, op, arg = int(ids[1]), int(ids[3]), POST_SIM_DICT[ids[4]][ids[5]]
        obj[sp].__dict__["operations"][op].__dict__[arg] = value

    values = {k: v for k, v in params.valuesdict().items() if "operation_" in k}
    if values and processors is None:
        raise ValueError(
            "The parameters include signal processor parameters, but no signal "
            "processors are given. Pass the list of SignalProcessor objects used to "
            "create the parameters."
        )
    _ = [set_value(processors, k, v) for k, v in values.items()]


def update_mrsim_obj_from_params(params, sim: Simulator, processors: list = None):
    """Update the mrsimulator Simulator and SignalProcessor objects from the LMFIT
    Parameters obj

    Args:
        params: Parameters object containing parameters for OLS minimization.
        sim: Simulator object.
        processors: A list of SignalProcessor objects corresponding to the methods in
            the Simulator object.
    """
    _update_simulator_from_LMFIT_params(params, sim)
    _update_processors_from_LMFIT_params(params, processors)


# def get_correct_data_order(method):
#     """If data has negative increment, reverse the data."""
#     if "experiment" in method._metadata:
#         return method._metadata["experiment"]
#     data = method.experiment
#     y = data.y[0].components[0]
#     idx = [-i - 1 for i, x in enumerate(data.x) if x.increment.value < 0]
#     method._metadata["experiment"] = y if idx == [] else np.flip(y, axis=tuple(idx))
#     return method._metadata["experiment"]


def _check_for_experiment_data(methods_list: list):
    """Ensures all Method objects in the passed list contain experimental data,
    otherwise, a ValueError is raised.

    Args:
        (list) methods_list: A list of Method objects

    Raises:
        ValueError if a method does not contain experimental data
    """
    # Get index of Method only if Method does not hold experimental data
    no_exp = [i for i, mth in enumerate(methods_list) if mth.experiment is None]

    if no_exp:  # At least one item in the list
        raise ValueError(
            f"No experimental data found for the method at index {no_exp}. "
            "Attach an experimental dataset to each method before fitting."
        )


def _get_processors(sim: Simulator, processors) -> list:
    """Return a list of signal processors, one for each method in the simulator. When
    processors is None, the processors apply no post-simulation processing."""
    if processors is None:
        return [sp.SignalProcessor() for _ in sim.methods]

    if isinstance(processors, tuple):
        processors = list(processors)
    processors = processors if isinstance(processors, list) else [processors]
    if len(processors) != len(sim.methods):
        raise ValueError(
            f"The number of signal processors ({len(processors)}) does not match the "
            f"number of methods ({len(sim.methods)}) in the simulator."
        )
    return processors


def LMFIT_min_function(
    params: Parameters,
    sim: Simulator,
    processors: list = None,
    sigma: list = None,
    **sim_kwargs,
):
    """The simulation routine to calculate the vector difference between simulation and
    experiment based on the parameters update.

    Args:
        params: Parameters object containing parameters for OLS minimization.
        sim: Simulator object.
        processors: A list of :py:class:~`mrsimulator.signal_processor.Processor`
            objects to apply post-simulation processing to the simulated spectra.
        sigma: A list of standard deviations corresponding to the experiments in the
            :py:attr:~`mrsimulator.Simulator.methods` attribute.
        sim_kwargs: Keyword arguments to pass to the
            :py:mth:~`mrsimulator.Simulator.run()` method.
    Returns:
        Array of the differences between the simulation and the experimental datasets.
    """
    # the parameters are applied to the processors given by the user, so that signal
    # processor parameters without processors raise an error.
    if processors is not None:
        processors = _get_processors(sim, processors)
    # check the arguments before the parameters are written to sim and processors.
    sigma = [1.0 for _ in sim.methods] if sigma is None else sigma
    sigma = list(sigma) if isinstance(sigma, (list, tuple)) else [sigma]
    sigma = [item.value if hasattr(item, "value") else item for item in sigma]
    if len(sigma) != len(sim.methods):
        raise ValueError(
            f"The number of sigma values ({len(sigma)}) does not match the number of "
            f"methods ({len(sim.methods)}) in the simulator."
        )

    _check_for_experiment_data(sim.methods)

    update_mrsim_obj_from_params(params, sim, processors)
    processors = _get_processors(sim, processors)

    sim.run(**sim_kwargs)

    processed_dataset = [
        item.apply_operations(dataset=data.simulation)
        for item, data in zip(processors, sim.methods)
    ]

    diff = np.asarray([])
    for processed_datum, mth, sigma_ in zip(processed_dataset, sim.methods, sigma):
        datum = 0
        for decomposed_datum in processed_datum.y:
            datum += decomposed_datum.components[0].real

        exp_data = mth.experiment.y[0].components[0]
        diff = np.append(diff, (exp_data - datum) / sigma_)
    return diff


def bestfit(sim: Simulator, processors: list = None):
    """Return a list of best-fit spectrum ordered relative to the methods in the
    simulator object.

    Args:
        Simulator sim: The simulator object.
        list processors: List of SignalProcessor objects ordered according to the
            methods in the simulator object.
    """
    processors = _get_processors(sim, processors)
    sim.run()

    return [
        proc.apply_operations(dataset=mth.simulation).real
        for mth, proc in zip(sim.methods, processors)
    ]


def add_csdm_dvs(data):
    new_data = data.split()
    new_csdm = 0
    for item in new_data:
        new_csdm += item
    return new_csdm if new_data != [] else None


def residuals(sim: Simulator, processors: list = None):
    """Return a list of residuals corresponding to the best-fit spectrum. The list is
    based on the order of methods in the simulator object.

    Args:
        Simulator sim: The simulator object.
        list processors: List of SignalProcessor objects ordered according to the
            methods in the simulator object."""
    fits = bestfit(sim, processors)
    residual_ = [add_csdm_dvs(item) for item in fits]

    for res, mth in zip(residual_, sim.methods):
        exp_data = mth.experiment.y[0].components[0]
        res.y[0].components[0] -= exp_data
        res.y[0].components[0] *= -1

    return residual_


def _apply_iso_shift(csdm_obj, iso_shift_ppm, larmor_freq):
    """Apply isotropic chemical shift to a CSDM object using the FFT shift theorem."""
    # `CSDM.fft()` performs an inverse FFT when the dimension follows the complex_fft
    # convention, and a forward FFT otherwise. The two use conjugate kernels, so the
    # phase ramp below must flip sign with the convention, else the spectrum shifts
    # the wrong way on datasets stored without complex_fft (e.g. Bruker imports).
    sign = 1.0 if csdm_obj.x[0].complex_fft else -1.0

    csdm_obj = csdm_obj.fft()
    time_dim = csdm_obj.x[0]
    time_coords = time_dim.coordinates.to("s").value

    # The signal is periodic in time. Wrap the coordinates onto the symmetric interval
    # [-T/2, T/2) so that the aliased negative-time half of the FID receives the same
    # phase ramp as it would at its true (negative) time. Without this, a frequency
    # dimension whose reciprocal dimension has no coordinates offset yields a one-sided
    # time axis [0, T) and a non-integer-bin shift distorts the spectrum.
    period = time_coords.size * abs(time_dim.increment.to("s").value)
    time_coords = (time_coords + period / 2) % period - period / 2

    # mrsimulator reverses the spectrum of negative gyromagnetic ratio nuclei so that
    # the ppm axis increases in the same direction for every isotope. The shift
    # direction therefore depends only on the Larmor frequency magnitude, not its sign.
    iso_shift_Hz = abs(larmor_freq) * iso_shift_ppm
    csdm_obj.y[0].components[0] *= np.exp(
        sign * np.pi * 2j * time_coords * iso_shift_Hz
    )
    csdm_obj = csdm_obj.fft()

    return csdm_obj


def _check_kernel_grid(method, exp_spectrum):
    """Raise a ValueError if the spectral grid of the method used to generate the
    lineshape kernel differs from the grid of the experiment spectrum by more than
    round-off, 0.001 of a bin. The kernel is
    placed directly on the experiment coordinates, so a mismatch, for example, an
    ascending method grid with a descending experiment axis, silently produces a
    shifted or mirrored spectrum."""
    dim = exp_spectrum.x[0].copy()
    if dim.coordinates.unit.physical_type == "dimensionless":
        dim.to("Hz", "nmr_frequency_ratio")
    exp_Hz = dim.coordinates.to("Hz").value

    sd = method.spectral_dimensions[0]
    method_Hz = sd.coordinates_Hz()
    # A tolerance of a small fraction of a bin allows for round-off only. A shift of
    # a fraction of a bin, such as half a bin, misplaces the kernel and is an error.
    tolerance = 1e-3 * abs(sd.spectral_width / sd.count)
    if exp_Hz.size != method_Hz.size or not np.allclose(
        exp_Hz, method_Hz, rtol=0, atol=tolerance
    ):
        raise ValueError(
            "The spectral grid of the lineshape kernel method does not match the "
            "experiment grid. Create the method spectral dimensions from the "
            "experiment using `get_spectral_dimensions(experiment)`."
        )


def make_distribution_params(
    spin_system_models: list, norm: float, skip_last: bool = False
) -> Parameters:
    """Generate LMfit Parameters object for spin system distribution model.
    The distribution has the following parameters:
    """
    n_dist = len(spin_system_models)

    expr_terms = []
    params = Parameters()
    for i, model in enumerate(spin_system_models):
        params = model.add_lmfit_params(params, i)

        # normalize the abundance, without modifying the model
        model_prefix = model.model_name
        params[f"{model_prefix}_{i}_abundance"].value = model.abundance * norm

        # Set last abundance parameter as a non-free variable
        if i < n_dist - 1 or skip_last:
            expr_terms.append(f"{model_prefix}_{i}_abundance")
        else:
            expr = "-".join(expr_terms)
            expr = "100" if expr == "" else f"100 - {expr}"
            params[f"{model_prefix}_{i}_abundance"].vary = False
            params[f"{model_prefix}_{i}_abundance"].expr = expr
    return params


def _generate_distribution_spectrum(
    params: Parameters,
    kernel: LineShapeKernel,
    spin_system_models: list,
    processor: sp.SignalProcessor = None,
) -> cp.CSDM:
    """Helper function for generating a spectrum from a set of LMfit Parameters and
    and arguments for defining the grid, kernel, etc. The other functions used in the
    least-squares minimization uses this function to reduce code overlap.

    Arguments:
        (Parameters) params: The LMfit parameters object holding parameters used during
            the least-squares minimization.
        (np.ndarray) kernel The pre-computed lineshape kernel.
        (list) spin_system_models:  A list of spin system model.
        (sp.SignalProcessor) processor: A
            :py:class:~`mrsimulator.signal_processor.Processor` object used to apply
            post-simulation signal processing to the resulting spectrum.
            TODO: expand processor to apply to individual distributions (as a list)

    Returns:
        Guess spectrum as a cp.CSDM object

    """
    method = kernel.method
    isotope = method.channels[0]
    larmor_freq = isotope.larmor_freq(B0=method.magnetic_flux_density) / 1.0e6  # MHz
    larmor_freq *= isotope.ref_larmor_ratio
    exp_spectrum = method.experiment
    # validate the grid once per experiment and method grid, not on every fit
    # evaluation.
    sd = method.spectral_dimensions[0]
    grid = (sd.count, sd.spectral_width, sd.reference_offset)
    checked = kernel._checked_experiment
    if checked is None or checked[0] is not exp_spectrum or checked[1] != grid:
        _check_kernel_grid(method, exp_spectrum)
        kernel._checked_experiment = (exp_spectrum, grid)

    guess_spectrum = exp_spectrum.copy()
    guess_spectrum.y[0].components[:] = 0  # Initialize guess spectrum with zeros
    dv = cp.as_dependent_variable(np.empty(guess_spectrum.y[0].components.size))

    for i, model in enumerate(spin_system_models):
        model.update_lmfit_params(params, i)
        _, _, amp = model.pdf(kernel.pos)

        # Dot amplitude with kernel, then package as CSDM object
        spec_tmp = cp.CSDM(dimensions=exp_spectrum.x, dependent_variables=[dv])
        spec_tmp.y[0].components[0] = np.dot(amp.ravel(), kernel.kernel)

        # Apply isotropic chemical shift to distribution using FFT shift theorem
        spec_tmp = _apply_iso_shift(
            csdm_obj=spec_tmp,
            iso_shift_ppm=model.mean_isotropic_chemical_shift,
            larmor_freq=larmor_freq,
        ).real
        spec_tmp *= model.abundance
        guess_spectrum.y[0].components[0] += spec_tmp.y[0].components[0]

    if processor is not None:
        _update_processors_from_LMFIT_params(params, [processor])
        guess_spectrum = _apply_processor_on_centered_time(processor, guess_spectrum)

    return guess_spectrum


def _apply_processor_on_centered_time(processor, spectrum):
    """Apply the signal processor to a spectrum on the experiment dimension. The
    apodization windows are symmetric about zero time, and convolve the spectrum only
    when the reciprocal (time) coordinates are centred at zero, as for the dimensions
    of a simulation. The dimension of an experiment, in general, holds no reciprocal
    coordinates offset and may run in either direction, so the operations are applied
    on a simulation-like dimension of the same grid, and the result is placed back on
    the experiment dimension."""
    exp_dim = spectrum.x[0]
    dim = exp_dim.copy()
    if dim.coordinates.unit.physical_type == "dimensionless":
        dim.to("Hz", "nmr_frequency_ratio")
    coords = dim.coordinates.to("Hz").value
    count = coords.size
    increment = abs(coords[1] - coords[0])
    descending = coords[1] < coords[0]

    sim_dim = cp.LinearDimension(
        count=count,
        increment=f"{increment} Hz",
        coordinates_offset=f"{coords.min() + (count // 2) * increment} Hz",
        complex_fft=True,
        reciprocal={"coordinates_offset": f"{-1 / (2 * increment)} s"},
    )
    y = spectrum.y[0].components[0]
    y = y[::-1] if descending else y
    dv = cp.as_dependent_variable(y)
    temp = cp.CSDM(dimensions=[sim_dim], dependent_variables=[dv])
    res = processor.apply_operations(dataset=temp).real.y[0].components[0]

    out = spectrum.copy()
    out.y[0].components[0] = res[::-1] if descending else res
    return out


def LMFIT_min_function_dist(
    params: Parameters,
    kernel: LineShapeKernel,
    spin_system_models: list,
    processor: sp.SignalProcessor = None,
) -> np.ndarray:
    """The minimization routine for fitting a set of Czjzek models to an experimental
    spectrum.

    Arguments:
        (Parameters) params: The LMfit parameters object holding parameters used during
            the least-squares minimization.
        (np.ndarray) kernel: The pre-computed lineshape kernel.
        (list) spin_system_models: A list of spin system distribution models.
        (sp.SignalProcessor) processor: A
            :py:class:~`mrsimulator.signal_processor.Processor` object used to apply
            post-simulation signal processing to the resulting spectrum.
            TODO: expand processor to apply to individual distributions (as a list)

        Returns:
            A residual array as a numpy array.
    """
    guess_spectrum = _generate_distribution_spectrum(
        params, kernel, spin_system_models, processor
    )
    exp_spectrum = kernel.method.experiment
    return (exp_spectrum - guess_spectrum).y[0].components[0]


def bestfit_dist(
    params: Parameters,
    kernel: LineShapeKernel,
    spin_system_models: list,
    processor: sp.SignalProcessor = None,
) -> cp.CSDM:
    """Returns the best-fit spectrum as a CSDM object"""
    return _generate_distribution_spectrum(
        params, kernel, spin_system_models, processor
    )


def residuals_dist(
    params: Parameters,
    kernel: LineShapeKernel,
    spin_system_models: list,
    processor: sp.SignalProcessor = None,
) -> cp.CSDM:
    """Returns the residuals spectrum as a CSDM object"""
    bestfit_ = _generate_distribution_spectrum(
        params, kernel, spin_system_models, processor
    )

    exp_spectrum = kernel.method.experiment
    return exp_spectrum - bestfit_
