"""
    SurfaceFluxes

Surface-layer flux calculations based on Monin-Obukhov similarity theory.
"""
module SurfaceFluxes

include("UniversalFunctions.jl")
include("Parameters.jl")

import Thermodynamics
const TD = Thermodynamics
const TP = Thermodynamics.Parameters

import RootSolvers as RS
import ClimaParams as CP
import ClimaParams: @params

import .UniversalFunctions
const UF = UniversalFunctions

import .Parameters
const SFP = Parameters
const APS = SFP.AbstractSurfaceFluxesParameters

const SolverScheme = UF.SolverScheme
const LayerAverageScheme = UF.LayerAverageScheme
const PointValueScheme = UF.PointValueScheme

# Top-level API
export surface_fluxes

# From bulk_fluxes.jl
export sensible_heat_flux,
    evaporation,
    latent_heat_flux,
    buoyancy_flux,
    momentum_fluxes,
    state_bulk_richardson_number

# From exchange_coefficients.jl
export drag_coefficient, heat_exchange_coefficient, heat_conductance

# From physical_scales.jl
export compute_physical_scale_coeff,
    compute_ustar,
    compute_theta_star,
    compute_q_star,
    surface_tke,
    scalar_variance,
    theta_variance,
    obukhov_length,
    obukhov_stability_parameter

# From types.jl
export SurfaceFluxConditions,
    SurfaceFluxConfig,
    FluxSpecs,
    SolverOptions,
    ConstantRoughnessParams,
    COARE3RoughnessParams,
    RaupachRoughnessParams,
    ConstantGustinessSpec,
    DeardorffGustinessSpec,
    FlooredDeardorffGustinessSpec,
    MoistModel,
    DryModel

# From roughness_sublayer.jl
export NoRoughnessSubLayer,
    LinearRSL,
    ExponentialRSL,
    rsl_profile_correction,
    rsl_corrected_profile

# From stability_cap.jl
export NoStabilityCap,
    ConstantStabilityCap, MaxHeatFluxStabilityCap, max_heat_flux_stability

# From types.jl (reference level conventions)
export ReferenceAboveSurface, ReferenceAboveApparentSink

# From utilities.jl
export surface_density,
    interior_vapor_specific_humidity,
    reference_height_valid,
    check_reference_height,
    reference_above_surface

# From wind_and_gustiness.jl
export minimum_wind_speed, without_floor

# From profile_recovery.jl
export compute_profile_value, screen_level_values

# From UniversalFunctions.jl (solver schemes)
export PointValueScheme, LayerAverageScheme

include("types.jl")
include("utilities.jl")
include("roughness_sublayer.jl")
include("stability_cap.jl")
include("roughness_lengths.jl")
include("input_builders.jl")
include("wind_and_gustiness.jl")
include("physical_scales.jl")
include("bulk_fluxes.jl")
include("exchange_coefficients.jl")
include("profile_recovery.jl")
include("create_parameters.jl")

@inline function default_solver_options(param_set::APS{FT}) where {FT}
    return SolverOptions{FT}()
end

@inline normalize_solver_options(param_set::APS{FT}, ::Nothing) where {FT} =
    default_solver_options(param_set)
@inline normalize_solver_options(param_set::APS{FT}, solver_opts::Int) where {FT} =
    SolverOptions{FT}(tol = FT(1e-2), maxiter = solver_opts)
@inline normalize_solver_options(
    param_set::APS{FT},
    solver_opts::SolverOptions{FT},
) where {FT} = solver_opts
@inline normalize_solver_options(
    param_set::APS{FT},
    solver_opts::SolverOptions,
) where {FT} =
    SolverOptions{FT}(
        tol = solver_opts.tol,
        rtol = solver_opts.rtol,
        maxiter = solver_opts.maxiter,
        forced_fixed_iters = solver_opts.forced_fixed_iters,
    )
@inline normalize_solver_options(param_set::APS{FT}, solver_opts) where {FT} =
    default_solver_options(param_set)  # Fallback: use defaults for unsupported types

"""
    eval_callback(callback, default, ζ, param_set, thermo_params, inputs)

Evaluate a surface state callback, returning `default` if callback is nothing or returns a non-Real value.
"""
@inline function eval_callback(callback, default, args...)
    if callback !== nothing
        val = callback(args...)
        return val isa Real ? val : default
    else
        return default
    end
end

"""
    with_sfc_guesses(inputs, T_sfc_guess, q_vap_sfc_guess)

Return a copy of `inputs` with updated surface temperature and humidity guesses.
Used to advance Newton iterates during the MOST solve without mutating the original inputs.
"""
@inline with_sfc_guesses(inputs, T_sfc_guess, q_vap_sfc_guess) =
    (; inputs..., T_sfc_guess, q_vap_sfc_guess)

@inline safe_T_sfc_guess(inputs) =
    inputs.T_sfc_guess === nothing ? inputs.T_int : inputs.T_sfc_guess

@inline safe_q_vap_sfc_guess(inputs) =
    inputs.q_vap_sfc_guess === nothing ? inputs.q_tot_int : inputs.q_vap_sfc_guess

@inline has_sfc_callbacks(inputs) =
    inputs.update_T_sfc !== nothing || inputs.update_q_vap_sfc !== nothing

"""
    surface_fluxes(
        param_set::APS,
        T_int,
        q_tot_int,
        q_liq_int,
        q_ice_int,
        ρ_int,
        T_sfc_guess,
        q_vap_sfc_guess,
        Φ_sfc,
        Δz,
        d,
        u_int = (0, 0),
        u_sfc = (0, 0),
        roughness_inputs = nothing,
        config = default_surface_flux_config(eltype(param_set)),
        scheme::SolverScheme = PointValueScheme(),
        solver_opts = nothing,
        flux_specs = nothing,
        update_T_sfc = nothing,
        update_q_vap_sfc = nothing,
    )

Core entry point for calculating surface fluxes using Monin-Obukhov Similarity Theory (MOST).

# Functionality
Calculates sensible heat flux, latent heat flux, momentum flux (stress), and friction velocity.

Can operate in four modes depending on inputs:
1. **Prescribed Coefficients**: If `Cd` and `Ch` are provided in `flux_specs`, fluxes are computed directly.
2. **Fully Prescribed Fluxes**: If `shf`, `lhf`, and `ustar` are provided, they are validated and the fluxes are returned.
3. **Prescribed Heat and Drag**: If `shf`, `lhf`, and `Cd` are provided, `ustar` is derived from `Cd` and wind speed.
4. **Iterative Solver**: Otherwise, iterates to find the Obukhov stability parameter `ζ`. Optional functions can be provided to calculate the skin temperature and skin humidity during the iteration.

# Arguments
- `param_set`: SurfaceFluxes parameters (containing thermodynamics and universal function params).
- `T_int`: Interior (air) temperature [K] at height `z`.
- `q_tot_int`: Interior total specific humidity [kg/kg].
- `q_liq_int`, `q_ice_int`: Interior liquid/ice specific humidity [kg/kg].
- `ρ_int`: Interior air density [kg/m^3].
- `T_sfc_guess`: Initial guess for surface temperature [K], updated via callback if provided.
- `q_vap_sfc_guess`: Initial guess for surface vapor specific humidity [kg/kg], updated via callback if provided.
- `Φ_sfc`: Surface geopotential [m^2/s^2].
- `Δz`: Height of the reference (interior) level [m], measured from the surface under
  [`ReferenceAboveSurface`](@ref) or from the apparent sink `d + z0m` under
  [`ReferenceAboveApparentSink`](@ref) (set in `config`).
- `d`: Displacement height [m]. The Monin-Obukhov profiles span the effective height
  `Δz - d` above `d`, where the surface state applies (see
  [`surface_geopotential`](@ref)).
- `u_int`: Tuple of interior wind components `(u, v)` [m/s].
- `u_sfc`: Tuple of surface wind components `(u, v)` [m/s]. (Usually `(0, 0)`).
- `roughness_inputs`: Optional container of parameters (e.g., the plant area index `PAI` and canopy height `h`) that are passed
  directly to the specific roughness model (e.g., `RaupachRoughnessParams`).
- `config`: [`SurfaceFluxConfig`](@ref) struct containing:
    - `roughness`: Model for roughness lengths (e.g., `ConstantRoughnessParams`, `COARE3RoughnessParams`).
      Note: This package currently assumes the roughness length for heat (`z0h`) is equal to the
      roughness length for scalars (`z0s`).
    - `gustiness`: Model for gustiness (e.g., `ConstantGustinessSpec`).
    - `moisture_model`: `DryModel` or `MoistModel`.
    - `rsl_model`: Roughness sublayer model (e.g., `NoRoughnessSubLayer`, `ExponentialRSL`).
    - `stability_cap`: Cap on the stability parameter in stable conditions (e.g.,
      `NoStabilityCap`, `MaxHeatFluxStabilityCap`).
    - `reference_level`: Convention for `Δz` (`ReferenceAboveSurface` or
      `ReferenceAboveApparentSink`).
- `scheme`: Discretization scheme (`PointValueScheme` or `LayerAverageScheme`).
- `solver_opts`: Options for the root solver (`maxiter`, `tol`, `rtol`, `forced_fixed_iters`).
- `flux_specs`: Optional `FluxSpecs` to prescribe specific constraints (e.g., `ustar`, `shf`, `Cd`).
- `update_T_sfc`: Optional callback
  `update_T_sfc(ζ, param_set, thermo_params, inputs, scheme, u_star, z0m, z0h)` that
  returns the surface temperature [K] during iteration.
- `update_q_vap_sfc`: Optional callback
  `update_q_vap_sfc(ζ, param_set, thermo_params, inputs, scheme, T_sfc, u_star, z0m, z0h)`
  that returns the surface vapor specific humidity [kg/kg] during iteration.

# Returns
A [`SurfaceFluxConditions`](@ref) struct containing:
- `shf`: Sensible Heat Flux [W/m^2].
- `lhf`: Latent Heat Flux [W/m^2].
- `evaporation`: Evaporation rate [kg/m^2/s].
- `ustar`: Friction velocity [m/s].
- `ρτxz`, `ρτyz`: Momentum flux components (stress) [N/m^2].
- `ζ`: Stability parameter `(z-d)/L` [-].
- `Cd`: Drag coefficient [-].
- `g_h`: Heat conductance [m/s].
- `T_sfc`, `q_vap_sfc`: Final iterated surface temperature [K] and vapor specific humidity [kg/kg].
- `L_MO`: Monin-Obukhov length [m].
- `L_eff`, `ζ_eff`: Effective Obukhov length [m] and stability parameter [-] at which
  the exchange coefficients were evaluated (equal to `L_MO` and `ζ` unless a stability
  cap is active).
- `converged`: Convergence status; `false`, with all other fields `NaN`, when the
  reference level lies at or below a roughness length (see
  [`reference_height_valid`](@ref) and [`check_reference_height`](@ref)).
"""
function surface_fluxes(
    param_set::APS,
    T_int,
    q_tot_int,
    q_liq_int,
    q_ice_int,
    ρ_int,
    T_sfc_guess,
    q_vap_sfc_guess,
    Φ_sfc,
    Δz,
    d,
    u_int = (0, 0),
    u_sfc = (0, 0),
    roughness_inputs = nothing,
    config = default_surface_flux_config(eltype(param_set)),
    scheme::SolverScheme = PointValueScheme(),
    solver_opts = nothing,
    flux_specs = nothing,
    update_T_sfc = nothing,
    update_q_vap_sfc = nothing,
)
    FT = eltype(param_set)

    # Build inputs: Use explicit positional constructor for
    # GPU compatibility (avoids kwargs)
    flux_specs_val = flux_specs === nothing ? FluxSpecs{FT}() : flux_specs

    inputs = build_surface_flux_inputs(
        T_int,
        q_tot_int,
        q_liq_int,
        q_ice_int,
        ρ_int,
        T_sfc_guess,
        q_vap_sfc_guess,
        Φ_sfc,
        Δz,
        d,
        u_int,
        u_sfc,
        config,
        roughness_inputs,
        flux_specs_val,
        update_T_sfc,
        update_q_vap_sfc,
    )

    return surface_fluxes(param_set, inputs, scheme, solver_opts)
end

"""
    surface_fluxes(param_set, inputs, scheme=PointValueScheme(), solver_opts=nothing)

Dispatch to the appropriate solver mode based on the availability of inputs (coefficients, fluxes, or state).
"""
function surface_fluxes(
    param_set::APS,
    inputs,
    scheme::SolverScheme = PointValueScheme(),
    solver_opts::Union{SolverOptions, Nothing} = nothing,
)
    # Roughness lengths independent of u★ are evaluated once here; the reference height
    # conversion and every residual evaluation of the solve read them from the inputs
    inputs = reference_above_surface(param_set, with_roughness_lengths(inputs, param_set))
    sc = surface_fluxes_by_mode(param_set, inputs, scheme, solver_opts)
    z0m, z0h = roughness_lengths(param_set, inputs, sc.ustar)
    return invalidate_unless(sc, reference_height_valid(inputs, z0m, z0h))
end

# Dispatch to the solver mode that the inputs select
@inline function surface_fluxes_by_mode(param_set::APS, inputs, scheme, solver_opts)
    # Case A: Coefficients known
    if inputs.Cd !== nothing && inputs.Ch !== nothing
        return compute_fluxes_given_coefficients(param_set, inputs, scheme)
    end

    # Case B: Fully Prescribed Fluxes (shf, lhf, ustar known)
    if inputs.shf !== nothing && inputs.lhf !== nothing && inputs.ustar !== nothing
        return compute_fluxes_from_prescribed(param_set, inputs, scheme)
    end

    # Case C: Prescribed Heat Fluxes and Drag Coefficient
    if inputs.shf !== nothing && inputs.lhf !== nothing && inputs.Cd !== nothing
        return compute_fluxes_with_prescribed_heat_and_drag(param_set, inputs, scheme)
    end

    # Case D: Standard MOST solve
    solver_opts_val = normalize_solver_options(param_set, solver_opts)
    return solve_monin_obukhov(param_set, inputs, scheme, solver_opts_val)
end

"""
    invalidate_unless(sc::SurfaceFluxConditions, valid::Bool)

Return `sc` when `valid`, and otherwise a copy with every floating-point field set to
`NaN` and `converged = false`. Written with `ifelse` so that it runs in GPU kernels,
where the solve cannot throw; see [`reference_height_valid`](@ref).
"""
@inline function invalidate_unless(sc::SurfaceFluxConditions{FT}, valid::Bool) where {FT}
    nan = FT(NaN)
    return SurfaceFluxConditions{FT}(
        ifelse(valid, sc.shf, nan),
        ifelse(valid, sc.lhf, nan),
        ifelse(valid, sc.evaporation, nan),
        ifelse(valid, sc.ρτxz, nan),
        ifelse(valid, sc.ρτyz, nan),
        ifelse(valid, sc.ustar, nan),
        ifelse(valid, sc.ζ, nan),
        ifelse(valid, sc.Cd, nan),
        ifelse(valid, sc.g_h, nan),
        ifelse(valid, sc.T_sfc, nan),
        ifelse(valid, sc.q_vap_sfc, nan),
        ifelse(valid, sc.L_MO, nan),
        ifelse(valid, sc.L_eff, nan),
        ifelse(valid, sc.ζ_eff, nan),
        sc.converged & valid,
    )
end

function default_surface_flux_config(::Type{FT}) where {FT}
    # Generic fallback used when the caller omits `config`. The roughness lengths come from
    # the `ConstantRoughnessParams` keyword defaults (z0m = 2e-4 m, z0s = 2e-5 m), which is
    # the single source of truth for the default roughness. Real applications pass an
    # explicit `config` or load roughness lengths from ClimaParams.
    return SurfaceFluxConfig(
        ConstantRoughnessParams{FT}(),
        ConstantGustinessSpec(FT(1)),
    )
end

# ------------------------------------------------------------------------------
# Solver Logic
# ------------------------------------------------------------------------------

"""
    compute_fluxes_given_coefficients(param_set, inputs, scheme)

Computes fluxes when Cd and Ch are already known.
"""
function compute_fluxes_given_coefficients(
    param_set::APS,
    inputs,
    scheme,
)
    thermo_params = SFP.thermodynamics_params(param_set)

    # Surface state from guesses (callbacks not used for prescribed coefficients)
    # Don't use type annotations here to allow for Dual numbers during AD
    T_sfc =
        inputs.T_sfc_guess === nothing ? inputs.T_int : inputs.T_sfc_guess
    q_vap_sfc =
        inputs.q_vap_sfc_guess === nothing ? inputs.q_tot_int :
        inputs.q_vap_sfc_guess
    ρ_sfc = surface_density(param_set, inputs, T_sfc, q_vap_sfc)

    # Coefficients (caller must ensure both are provided)
    FT = eltype(param_set)
    Cd = float_parameter(FT, inputs.Cd)
    Ch = float_parameter(FT, inputs.Ch)

    # First pass: compute fluxes with zero buoyancy flux for gustiness
    b_flux_init = FT(0)
    (shf, lhf, E, ρτxz, ρτyz) = compute_flux_components(
        param_set, inputs, Ch, Cd, T_sfc, q_vap_sfc, ρ_sfc, b_flux_init,
    )

    # Now compute actual buoyancy flux from the fluxes. (This and the following
    # second pass computation could be skipped if gustiness does not depend on
    # buoyancy flux.)
    b_flux = buoyancy_flux(
        param_set,
        shf,
        lhf,
        T_sfc,
        ρ_sfc,
        q_vap_sfc,
        inputs.q_liq_int,
        inputs.q_ice_int,
        inputs.moisture_model,
    )

    # Second pass: recompute with correct buoyancy flux for gustiness
    (shf, lhf, E, ρτxz, ρτyz) = compute_flux_components(
        param_set, inputs, Ch, Cd, T_sfc, q_vap_sfc, ρ_sfc, b_flux,
    )

    # Compute ustar from Cd: u*^2 = Cd * ΔU^2
    ΔU = windspeed(inputs, param_set, b_flux)
    ΔU_safe = max(ΔU, eps(typeof(ΔU)))
    ustar = sqrt(Cd) * ΔU_safe

    # Compute g_h
    g_h = Ch * ΔU_safe

    # Derived L_MO and stability parameter
    L_MO = obukhov_length(param_set, ustar, b_flux)
    Δz_eff = effective_height(param_set, inputs)
    ζ = obukhov_stability_parameter(param_set, Δz_eff, ustar, b_flux)

    return SurfaceFluxConditions(
        shf, lhf, E,
        ρτxz, ρτyz,
        ustar, ζ, Cd, g_h,
        T_sfc, q_vap_sfc,
        L_MO, L_MO, ζ,
        true,
    )
end

"""
    compute_fluxes_from_prescribed(param_set, inputs, scheme)

Computes diagnostics when ustar, shf, lhf are all prescribed.
"""
function compute_fluxes_from_prescribed(param_set::APS, inputs, scheme)
    thermo_params = SFP.thermodynamics_params(param_set)
    model = inputs.moisture_model
    T_sfc =
        inputs.T_sfc_guess === nothing ? inputs.T_int : inputs.T_sfc_guess
    q_vap_sfc =
        inputs.q_vap_sfc_guess === nothing ? inputs.q_tot_int :
        inputs.q_vap_sfc_guess
    ρ_sfc = surface_density(param_set, inputs, T_sfc, q_vap_sfc)

    # Use prescribed flux values directly
    shf = inputs.shf
    lhf = inputs.lhf
    ustar = inputs.ustar

    # Compute E consistent with prescribed LHF
    LH_v0 = TP.LH_v0(thermo_params)
    E = lhf / LH_v0

    # Compute buoyancy flux from prescribed fluxes
    b_flux = buoyancy_flux(
        param_set,
        shf,
        lhf,
        T_sfc,
        ρ_sfc,
        q_vap_sfc,
        inputs.q_liq_int,
        inputs.q_ice_int,
        model,
    )

    # Compute L_MO and stability parameter
    L_MO = obukhov_length(param_set, ustar, b_flux)
    Δz_eff = effective_height(param_set, inputs)
    ζ = obukhov_stability_parameter(param_set, Δz_eff, ustar, b_flux)

    # Compute Coefficients with division-by-zero guard
    ΔU = windspeed(inputs, param_set, b_flux)
    ΔU_safe = max(ΔU, eps(typeof(ΔU)))
    Cd = (ustar / ΔU_safe)^2

    # Roughness lengths at this ustar (set once per solve if independent of ustar)
    # Note: We assume z0h = z0s (scalar roughness) for now
    z0m, z0h = roughness_lengths(param_set, inputs, ustar)

    # Compute g_h, with the stability cap (if any) evaluated at the roughness length
    # implied by the prescribed friction velocity
    inputs = with_stability_cap(inputs, param_set, scheme, z0m)
    g_h = heat_conductance(param_set, ζ, ustar, inputs, z0m, z0h, scheme)
    L_eff = effective_obukhov_length(inputs, ζ, Δz_eff, L_MO)

    # Compute momentum fluxes using Cd
    gustiness = gustiness_value(inputs.gustiness_model, param_set, b_flux)
    (ρτxz, ρτyz) = momentum_fluxes(Cd, inputs, ρ_sfc, gustiness)

    return SurfaceFluxConditions(
        shf, lhf, E,
        ρτxz, ρτyz,
        ustar, ζ, Cd, g_h,
        T_sfc, q_vap_sfc,
        L_MO, L_eff, capped_stability(inputs, ζ),
        true,
    )
end

"""
    compute_fluxes_with_prescribed_heat_and_drag(param_set, inputs, scheme)

Computes diagnostics when `shf`, `lhf`, and `Cd` are prescribed.
Returns a [`SurfaceFluxConditions`](@ref) struct.
"""
function compute_fluxes_with_prescribed_heat_and_drag(
    param_set::APS,
    inputs,
    scheme,
)
    thermo_params = SFP.thermodynamics_params(param_set)
    model = inputs.moisture_model

    T_sfc = inputs.T_sfc_guess === nothing ? inputs.T_int : inputs.T_sfc_guess
    q_vap_sfc =
        inputs.q_vap_sfc_guess === nothing ? inputs.q_tot_int : inputs.q_vap_sfc_guess
    ρ_sfc = surface_density(param_set, inputs, T_sfc, q_vap_sfc)

    # Use prescribed values
    shf = inputs.shf
    lhf = inputs.lhf
    Cd = inputs.Cd

    # Compute E consistent with prescribed LHF
    LH_v0 = TP.LH_v0(thermo_params)
    E = lhf / LH_v0

    # Compute buoyancy flux from prescribed fluxes
    b_flux = buoyancy_flux(
        param_set,
        shf,
        lhf,
        T_sfc,
        ρ_sfc,
        q_vap_sfc,
        inputs.q_liq_int,
        inputs.q_ice_int,
        model,
    )

    # Compute wind speed (accounting for gustiness via b_flux)
    ΔU = windspeed(inputs, param_set, b_flux)
    ΔU_safe = max(ΔU, eps(typeof(ΔU)))

    # Compute ustar from Cd and wind speed
    # τ = ρ Cd ΔU^2 = ρ ustar^2  => ustar = sqrt(Cd) * ΔU
    ustar = sqrt(Cd) * ΔU_safe

    # Compute L_MO and stability parameter
    L_MO = obukhov_length(param_set, ustar, b_flux)
    Δz_eff = effective_height(param_set, inputs)
    ζ = obukhov_stability_parameter(param_set, Δz_eff, ustar, b_flux)

    # Roughness lengths at this ustar (set once per solve if independent of ustar)
    # Note: We assume z0h = z0s (scalar roughness) for now
    z0m, z0h = roughness_lengths(param_set, inputs, ustar)

    # Compute g_h, with the stability cap (if any) evaluated at the roughness length
    # implied by the derived friction velocity
    inputs = with_stability_cap(inputs, param_set, scheme, z0m)
    g_h = heat_conductance(param_set, ζ, ustar, inputs, z0m, z0h, scheme)
    L_eff = effective_obukhov_length(inputs, ζ, Δz_eff, L_MO)

    # Compute momentum fluxes using Cd
    gustiness = gustiness_value(inputs.gustiness_model, param_set, b_flux)
    (ρτxz, ρτyz) = momentum_fluxes(Cd, inputs, ρ_sfc, gustiness)

    return SurfaceFluxConditions(
        shf, lhf, E,
        ρτxz, ρτyz,
        ustar, ζ, Cd, g_h,
        T_sfc, q_vap_sfc,
        L_MO, L_eff, capped_stability(inputs, ζ),
        true,
    )
end

"""
    compute_flux_components(param_set, inputs, Ch, Cd, Ts, qs, ρ_sfc, b_flux)

Computes the individual flux components (sensible heat, latent heat, buoyancy, momentum)
given the exchange coefficients and surface state.
"""
@inline function compute_flux_components(
    param_set::APS,
    inputs,
    Ch,
    Cd,
    Ts,
    qs,
    ρ_sfc,
    b_flux,
)
    g_h = Ch * windspeed(inputs, param_set, b_flux)

    model = inputs.moisture_model
    q_vap_int = interior_vapor_specific_humidity(inputs)
    E = evaporation(param_set, inputs, g_h, q_vap_int, qs, ρ_sfc, model)
    lhf = latent_heat_flux(param_set, inputs, E, model)
    shf = sensible_heat_flux(param_set, inputs, g_h, inputs.T_int, Ts, ρ_sfc, E)

    # Momentum fluxes
    gustiness = gustiness_value(inputs.gustiness_model, param_set, b_flux)
    (ρτxz, ρτyz) = momentum_fluxes(Cd, inputs, ρ_sfc, gustiness)

    return (shf, lhf, E, ρτxz, ρτyz)
end

"""
    bulk_richardson_number(uf_params, rsl_model, Δz_eff, ζ, z0m, z0h, scheme, ζ_cap = nothing)

Bulk Richardson number used inside the stability solver residual, including any
roughness sublayer (RSL) correction and stability cap.

Computes `ζ · F̂_h / F̂_m²` where `F̂ = F + P` includes the roughness sublayer
correction (see [`rsl_corrected_profile`](@ref)), and the profiles `F̂` are evaluated
at the capped stability parameter `min(ζ, ζ_cap)` (no cap if `ζ_cap === nothing`),
so that `Ri_b` increases linearly with `ζ` beyond the cap. Reduces to the standard
[`UF.bulk_richardson_number`](@ref) when `rsl_model` is [`NoRoughnessSubLayer`](@ref)
and there is no cap, since the correction `P` is then zero for both momentum and
heat transport.
"""
@inline function bulk_richardson_number(
    uf_params,
    rsl_model,
    Δz_eff,
    ζ,
    z0m,
    z0h,
    scheme,
    ζ_cap = nothing,
)
    ζ_c = capped_stability(ζ, ζ_cap)
    F̂_m = rsl_corrected_profile(
        uf_params,
        rsl_model,
        Δz_eff,
        ζ_c,
        z0m,
        UF.MomentumTransport(),
        scheme,
    )
    F̂_h = rsl_corrected_profile(
        uf_params,
        rsl_model,
        Δz_eff,
        ζ_c,
        z0h,
        UF.HeatTransport(),
        scheme,
    )
    return ζ * F̂_h / F̂_m^2
end

"""
    bulk_richardson_number(param_set, inputs, scheme, ζ, z0m, z0h)

Bulk Richardson number `ζ F̂_h / F̂_m²` of the profiles at `ζ`, from the coefficients
`ϕ_m = κ / F̂_m` and `ϕ_h = κ / F̂_h` of [`physical_scale_coeff`](@ref) for `inputs`
(evaluated at the capped stability parameter): `ζ ϕ_m² / (κ ϕ_h)`.
"""
@inline function bulk_richardson_number(param_set::APS, inputs, scheme, ζ, z0m, z0h)
    κ = SFP.von_karman_const(param_set)
    ϕ_m = physical_scale_coeff(param_set, inputs, scheme, ζ, z0m, UF.MomentumTransport())
    ϕ_h = physical_scale_coeff(param_set, inputs, scheme, ζ, z0h, UF.HeatTransport())
    return ζ * ϕ_m^2 / (κ * ϕ_h)
end

# Secant step from two successive fixed-point increments `dx0 = x1 - x0` and
# `dx1 = x2 - x1`. When the increments have opposite signs, returns the secant
# root of `Φ(x) - x = 0` clamped between `x0` and `x1`; otherwise returns `x2`.
@inline function secant_step(x0, dx0, dx1)
    flipped = dx0 * dx1 < zero(dx0)
    denom_safe = non_zero(dx0 - dx1)
    x_sec = x0 + dx0 * (dx0 / denom_safe)
    lo = min(x0, x0 + dx0)
    hi = max(x0, x0 + dx0)
    return ifelse(flipped, clamp(x_sec, lo, hi), x0 + dx0 + dx1)
end

# Surface state at stability parameter `ζ` for temperature `T` and humidity `q`
# (matching the guesses of `inputs`): surface air density `ρ_sfc`, virtual
# potential temperature excess `Δθ_v` and interior value `θ_v_int`, effective
# wind speed `ΔU`, friction velocity `u_star`, and roughness lengths `z0m`,
# `z0h`. When `ustar_implies_windspeed(inputs)` holds, `u_star = ϕ_m ΔU` is
# evaluated from `ΔU` and `inputs.ϕ_m`; otherwise `compute_ustar_and_roughness`
# and `windspeed` evaluate them.
@inline function surface_state(param_set, inputs, scheme, ζ, T, q)
    thermodynamic_state = surface_thermodynamic_state(param_set, inputs, T, q)
    (; Δθ_v, θ_v_int) = thermodynamic_state
    if ustar_implies_windspeed(inputs)
        z0m = inputs.z0m
        z0h = inputs.z0h
        gustiness = gustiness_value(
            inputs.gustiness_model,
            param_set,
            ζ,
            zero(T),
            inputs,
            scheme,
            Δθ_v,
            θ_v_int,
        )
        ΔU = windspeed(inputs, gustiness)
        u_star = ΔU * inputs.ϕ_m
    else
        u_star, z0m, z0h = compute_ustar_and_roughness(param_set, ζ, inputs, scheme)
        ΔU = windspeed(param_set, ζ, u_star, inputs, scheme)
    end
    return (; thermodynamic_state..., ΔU, u_star, z0m, z0h)
end

# Thermodynamic part of `surface_state` for temperature `T` and humidity `q`:
# surface air density `ρ_sfc`, virtual potential temperature excess `Δθ_v`, and
# interior value `θ_v_int`.
@inline function surface_thermodynamic_state(param_set, inputs, T, q)
    ρ_sfc = surface_density(param_set, inputs, T, q)
    θ_v_sfc, θ_v_int = virtual_pottemps(param_set, inputs, T, ρ_sfc, q)
    return (; T, q, ρ_sfc, Δθ_v = θ_v_sfc - θ_v_int, θ_v_int)
end

# Two-stage surface-callback update at fixed stability parameter `ζ`, starting
# from `state_0` (`surface_state`).
#
# At low wind speed with buoyancy-dependent gustiness, a single callback step
# can oscillate between a low-wind state (weak heat conductance, warm or moist
# surface, `Δθ_v > 0`) and a high-wind state (strong conductance, cooler or
# drier surface, `Δθ_v ≤ 0`). Evaluating the callbacks a second time from the
# first output `(T_1, q_1)` samples both states and their wind speeds `U_0` and
# `U_1`.
#
# When `U_0` and `U_1` agree, `secant_step` damps any sign flip between the two
# increments. When they differ, ordering the two evaluations as `U_lo < U_hi`
# gives outputs `(T_lo_out, q_lo_out)` and `(T_hi_out, q_hi_out)`, where `U_hi`
# was driven by input buoyancy `Δθv_hi_in > 0`. Since convective gustiness
# scales as `U² ∝ max(Δθ_v, 0)`, a wind `U(w) = U_lo + w (U_hi - U_lo)` requires
# buoyancy `Δθv_hi_in (U(w) / U_hi)²`. Blending the outputs with weight
# `w ∈ [0, 1]` in `(T, T q)` makes the output buoyancy linear in `w`,
# `Δθv_out(w) = Δθv_lo_out - w D_out`, and matching it to the required buoyancy
# gives a quadratic for `w`.
#
# Over a drying surface, the humidity excess `Δq = q_sfc - q_air` decreases
# inversely with wind speed (`ρ_q = Δq_lo / Δq_hi > 1`, capped at 8), so the
# blend at weight `w` corresponds to a smaller fraction `k_0 w` of the wind
# step `U_hi - U_lo`, with `k_0 = Δq_hi / Δq(w_0)` evaluated at the first-order
# weight `w_0`.
#
# When the wind speed at fixed `ζ` is independent of the surface state
# (`wind_depends_on_surface_state`), the low- and high-wind states coincide, and
# the first output `(T_1, q_1)` is returned.
@inline function step_surface_callbacks(
    param_set,
    inputs,
    scheme,
    thermo_params,
    ζ,
    state_0,
)
    T_0 = state_0.T
    q_0 = state_0.q
    T_1 = eval_callback(
        inputs.update_T_sfc,
        T_0,
        ζ,
        param_set,
        thermo_params,
        inputs,
        scheme,
        state_0.u_star,
        state_0.z0m,
        state_0.z0h,
    )
    q_1 = eval_callback(
        inputs.update_q_vap_sfc,
        q_0,
        ζ,
        param_set,
        thermo_params,
        inputs,
        scheme,
        T_1,
        state_0.u_star,
        state_0.z0m,
        state_0.z0h,
    )

    if !wind_depends_on_surface_state(inputs.gustiness_model)
        return T_1, q_1
    end

    inputs_1 = with_sfc_guesses(inputs, T_1, q_1)
    state_1 = surface_state(param_set, inputs_1, scheme, ζ, T_1, q_1)
    T_2 = eval_callback(
        inputs_1.update_T_sfc,
        T_1,
        ζ,
        param_set,
        thermo_params,
        inputs_1,
        scheme,
        state_1.u_star,
        state_1.z0m,
        state_1.z0h,
    )
    q_2 = eval_callback(
        inputs_1.update_q_vap_sfc,
        q_1,
        ζ,
        param_set,
        thermo_params,
        inputs_1,
        scheme,
        T_2,
        state_1.u_star,
        state_1.z0m,
        state_1.z0h,
    )

    U_0 = state_0.ΔU
    U_1 = state_1.ΔU
    Δθv_0 = state_0.Δθ_v
    Δθv_1 = state_1.Δθ_v
    Δθv_2 = surface_thermodynamic_state(param_set, inputs_1, T_2, q_2).Δθ_v

    swap = U_0 > U_1
    U_lo = ifelse(swap, U_1, U_0)
    U_hi = ifelse(swap, U_0, U_1)
    T_lo_out = ifelse(swap, T_2, T_1)
    q_lo_out = ifelse(swap, q_2, q_1)
    Δθv_lo_out = ifelse(swap, Δθv_2, Δθv_1)

    T_hi_out = ifelse(swap, T_1, T_2)
    q_hi_out = ifelse(swap, q_1, q_2)
    Δθv_hi_in = ifelse(swap, Δθv_0, Δθv_1)
    Δθv_hi_out = ifelse(swap, Δθv_1, Δθv_2)

    U_hi_safe = max(U_hi, eps(typeof(U_hi)))
    Δθv_lo_req = Δθv_hi_in * (U_lo / U_hi_safe)^2
    r_lo = Δθv_lo_out - Δθv_lo_req
    r_hi = Δθv_hi_out - Δθv_hi_in

    q_air = interior_vapor_specific_humidity(inputs)
    Δq_lo = q_lo_out - q_air
    Δq_hi = q_hi_out - q_air
    Δq_hi_safe = non_zero(Δq_hi)
    q_ratio = Δq_lo / Δq_hi_safe
    ratio_q = clamp(q_ratio, one(q_ratio), oftype(q_ratio, 8))
    ρ_q = ifelse(
        (Δq_lo * Δq_hi > zero(Δq_lo)) & (abs(Δq_lo) > abs(Δq_hi)),
        ratio_q,
        one(ratio_q),
    )

    Δθv_diff = Δθv_lo_out - Δθv_hi_out
    D_out = max(Δθv_diff, eps(typeof(Δθv_diff)))
    Δb_raw = Δθv_hi_in - Δθv_lo_req
    Δb = max(Δb_raw, zero(Δb_raw))
    U_sum = U_hi + U_lo
    α = (U_hi - U_lo) / max(U_sum, eps(typeof(U_sum)))
    r_lo_pos = max(r_lo, zero(r_lo))
    w_0_raw = r_lo_pos / (D_out + Δb / ρ_q)
    w_0 = clamp(w_0_raw, zero(w_0_raw), one(w_0_raw))
    k_0 = inv(max(ρ_q - (ρ_q - one(ρ_q)) * w_0, one(ρ_q)))
    A = α * k_0^2 * Δb
    B = D_out + (one(α) - α) * k_0 * Δb
    disc_raw = B^2 + 4 * A * r_lo_pos
    disc = max(disc_raw, zero(disc_raw))
    denom = B + sqrt(disc)
    w_quad_raw = 2 * r_lo_pos / max(denom, eps(typeof(denom)))
    w_quad = clamp(w_quad_raw, zero(w_quad_raw), one(w_quad_raw))
    w = ifelse(
        r_lo <= zero(r_lo),
        zero(w_quad),
        ifelse(r_hi >= zero(r_hi), one(w_quad), w_quad),
    )

    T_wind =
        inputs.update_T_sfc === nothing ? T_0 :
        (one(w) - w) * T_lo_out + w * T_hi_out
    q_wind =
        inputs.update_q_vap_sfc === nothing ? q_0 :
        ((one(w) - w) * T_lo_out * q_lo_out + w * T_hi_out * q_hi_out) /
        max(T_wind, eps(typeof(T_wind)))

    T_sec = secant_step(T_0, T_1 - T_0, T_2 - T_1)
    q_sec = secant_step(q_0, q_1 - q_0, q_2 - q_1)

    U_scale = max(U_0, U_1, one(U_0))
    wind_varied = abs(U_1 - U_0) > eps(typeof(U_scale)) * U_scale
    T_new = ifelse(wind_varied, T_wind, T_sec)
    q_new = ifelse(wind_varied, q_wind, q_sec)
    return T_new, q_new
end

"""
    solver_surface_state(param_set, inputs, scheme, thermo_params, ζ, T_sfc, q_vap_sfc)
        -> (inputs, state)

Return `(inputs, state)` for the candidate stability parameter `ζ`, starting
from surface temperature `T_sfc` and humidity `q_vap_sfc`. When the roughness
lengths are stored in `inputs`, the profile coefficients at `ζ` are stored
first ([`with_profile_coefficients`](@ref)). When surface callbacks are
present, `T_sfc` and `q_vap_sfc` are updated by `step_surface_callbacks`, and
the returned `inputs` and `state` (`surface_state`) are evaluated at the
updated surface state. For gustiness models whose wind speed at fixed `ζ` is
independent of the surface state ([`wind_depends_on_surface_state`](@ref)), only
the thermodynamic part of `state` is re-evaluated.
"""
@inline function solver_surface_state(
    param_set,
    inputs,
    scheme,
    thermo_params,
    ζ,
    T_sfc,
    q_vap_sfc,
)
    if get(inputs, :z0m, nothing) !== nothing
        inputs =
            with_profile_coefficients(inputs, param_set, scheme, ζ, inputs.z0m, inputs.z0h)
    end
    state = surface_state(param_set, inputs, scheme, ζ, T_sfc, q_vap_sfc)
    if has_sfc_callbacks(inputs)
        T_sfc_new, q_vap_sfc_new =
            step_surface_callbacks(param_set, inputs, scheme, thermo_params, ζ, state)
        inputs = with_sfc_guesses(inputs, T_sfc_new, q_vap_sfc_new)
        if wind_depends_on_surface_state(inputs.gustiness_model)
            state = surface_state(param_set, inputs, scheme, ζ, T_sfc_new, q_vap_sfc_new)
        else
            state = merge(
                state,
                surface_thermodynamic_state(param_set, inputs, T_sfc_new, q_vap_sfc_new),
            )
        end
    end
    return inputs, state
end

"""
    evaluate_monin_obukhov_residual(
        param_set, inputs, scheme, thermo_params, ζ,
        T_sfc_guess_safe, q_vap_sfc_guess_safe,
    ) -> (residual, T_sfc_new, q_vap_sfc_new)

Evaluate the MOST residual `Ri_b(ζ) − Ri_b(state)` for a candidate stability
parameter `ζ`, at the surface state of [`solver_surface_state`](@ref) (advanced by
the surface-state callbacks, if present). Returns the residual together with the
surface temperature and humidity of that state, so iterative solvers can advance
the surface guesses across ζ iterations.
"""
function evaluate_monin_obukhov_residual(
    param_set,
    inputs,
    scheme,
    thermo_params,
    ζ,
    T_sfc_guess_safe,
    q_vap_sfc_guess_safe,
)
    inputs, state = solver_surface_state(
        param_set,
        inputs,
        scheme,
        thermo_params,
        ζ,
        T_sfc_guess_safe,
        q_vap_sfc_guess_safe,
    )
    Rib_state = bulk_richardson_number_of_state(
        param_set,
        inputs,
        state.Δθ_v,
        state.θ_v_int,
        state.ΔU,
    )
    Rib_theory = bulk_richardson_number(param_set, inputs, scheme, ζ, state.z0m, state.z0h)
    return Rib_theory - Rib_state, state.T, state.q
end

struct ResidualFunction{PS, I, TP, SCH} <: Function
    param_set::PS
    inputs::I
    scheme::SCH
    thermo_params::TP
end

function (rf::ResidualFunction)(ζ)
    inputs = rf.inputs
    residual, _, _ = evaluate_monin_obukhov_residual(
        rf.param_set,
        inputs,
        rf.scheme,
        rf.thermo_params,
        ζ,
        safe_T_sfc_guess(inputs),
        safe_q_vap_sfc_guess(inputs),
    )
    return residual
end

# ---------------------------------------------------------------------------
# Shared utilities for the ζ solve. Both the callback-free
# (`solve_stability_param`) and callback (`solve_stability_param_cb`) paths use
# identical branch detection, bracketing, and final-interpolant/convergence
# logic - but `solve_stability_param` uses RootSolvers.jl

# The residual at neutral stability,
# `f(0) = -Ri_b_state`, indicates the branch: stable (ζ > 0) for `f(0) <= 0`,
# unstable (ζ < 0) otherwise. Returns the four probe points `(p1, m1, p2, p3)`:
# `±1` on both branches and `|ζ| = p2, ζ_max` on the indicated branch, where the mid
# probe `p2 = 10` moves out to a stability cap that lies in `(10, ζ_max)` on the stable
# branch, so that the far probe extrapolates from the linear regime beyond the cap
# (see `monin_obukhov_far_probe`). `sgn`
# inherits the numeric type of the residual (e.g., Dual) so all iterates
# promote consistently under automatic differentiation.
@inline function monin_obukhov_probe_points(r0, ζ_max::FT, ζ_cap = nothing) where {FT}
    sgn = ifelse(r0 <= zero(r0), one(r0), -one(r0))
    p2 = monin_obukhov_mid_probe(ζ_cap, ζ_max)
    p2 = ifelse(sgn > zero(sgn), p2, oftype(p2, 10))  # the cap acts on the stable branch
    return sgn, -sgn, p2 * sgn, ζ_max * sgn
end
@inline monin_obukhov_mid_probe(::Nothing, ζ_max::FT) where {FT} = FT(10)
@inline monin_obukhov_mid_probe(ζ_cap, ζ_max::FT) where {FT} =
    max(FT(10), min(ζ_cap, ζ_max))

# Far probe on the stable branch with a stability cap. Beyond the cap, the theoretical
# Ri_b is linear in ζ, so a root always exists, but it can exceed ζ_max (strong
# stratification at low wind speed). Without a cap, the far probe stays at ±ζ_max
# (the supercritical saturation limit). With a cap, the secant through the probes at
# ζ = 0 and ζ = p2 extrapolates the root. Beyond the cap,
# Ri_b(ζ) = ζ Ri_b(ζ_cap)/ζ_cap is a line through the origin, and p2 ≥ ζ_cap for caps
# within the solver's range (see `monin_obukhov_probe_points`), so for a fixed surface
# state the extrapolation is exact. (Ri_b is concave below the cap for the stable
# universal functions, so a secant ending below the cap would underestimate the root.)
# The probe is moved to twice the extrapolated root (margin for the dependence of the
# surface state on ζ through callbacks, gustiness, and roughness) only if the
# extrapolated root exceeds ζ_max.
@inline monin_obukhov_far_probe(::Nothing, p3, p2, r0, r2) = p3
@inline function monin_obukhov_far_probe(ζ_cap, p3, p2, r0, r2)
    s = (r2 - r0) / p2
    ζ_root = p2 - r2 / s
    extend =
        (p3 > zero(p3)) & (r2 < zero(r2)) & (s > zero(s)) & isfinite(ζ_root) & (ζ_root > p3)
    return ifelse(extend, 2 * ζ_root, p3)
end

# Bracket selection from the five probe residuals, innermost sign change first:
# `(0, ±1)` on the indicated branch, `(0, ∓1)` on the opposite branch (covers
# transitional states whose callbacks put the root on the branch opposite to
# the `f(0)` indication), then `(±1, ±10)` and `(±10, ±ζ_max)`. Returns
# `(bracketed, a, fa, b, fb)`; when `bracketed == false` no root exists in the
# physical range and the caller's refinement result is discarded.
@inline function monin_obukhov_bracket(r0, r1, rm1, r2, r3, p1, m1, p2, p3)
    c1 = r0 * r1 <= 0
    cm = r0 * rm1 <= 0
    c2 = r1 * r2 <= 0
    c3 = r2 * r3 <= 0
    bracketed = c1 | cm | c2 | c3

    a = ifelse(c1 | cm, zero(r0), ifelse(c2, p1, p2))
    fa = ifelse(c1 | cm, r0, ifelse(c2, r1, r2))
    b = ifelse(c1, p1, ifelse(cm, m1, ifelse(c2, p2, p3)))
    fb = ifelse(c1, r1, ifelse(cm, rm1, ifelse(c2, r2, r3)))
    return bracketed, a, fa, b, fb
end

# Final regula falsi interpolant of the last bracket `[(x0, y0), (x1, y1)]` and
# the shared convergence flag, for both solve paths. The interpolant improves on
# the last evaluated point `x_fallback` (the last iterate) with no further
# residual evaluation; `x_fallback` is used when the interpolant falls outside
# the bracket.
# `solver_converged` is the refinement loop's
# early-exit flag — `RootSolvers`' `sol.converged` for the callback-free path,
# the inlined loop's break flag for the callback path. Returns `(ζ, converged)`,
# where `ζ` saturates at `p3` in the no-root case and `converged` is true when a
# sign change was bracketed and either the solver exited early, the final
# bracket width satisfies the tolerances, or the step from the last iterate to
# the final interpolant (the next regula falsi iterate) satisfies the tolerances.
@inline function monin_obukhov_finalize(
    x0,
    x1,
    y0,
    y1,
    x_fallback,
    bracketed,
    solver_converged,
    p3,
    options,
)
    x_last = (x0 * y1 - x1 * y0) / (y1 - y0)
    lo = min(x0, x1)
    hi = max(x0, x1)
    use_last = isfinite(x_last) & (lo <= x_last) & (x_last <= hi)
    x = ifelse(use_last, x_last, x_fallback)
    width = abs(x1 - x0)
    # The bracket width is not a reliable criterion for regula falsi, where one
    # endpoint can stay fixed (e.g., for a residual that is linear in ζ, as beyond a
    # stability cap, the root is hit exactly and the far endpoint never moves). As in
    # RootSolvers' tolerance-checked mode, the step between the last iterate
    # `x_fallback` and the next one (the final interpolant) is also accepted.
    step = abs(x_last - x_fallback)
    tol_met =
        (width < options.tol) | (width < options.rtol * abs(x)) |
        (use_last & ((step < options.tol) | (step < options.rtol * abs(x))))
    ζ = ifelse(bracketed, x, p3)
    converged = bracketed && (solver_converged || tol_met)
    return ζ, converged
end

"""
    solve_stability_param(root_function, ζ_max, options, ζ_cap = nothing)

GPU-friendly solver for the stability parameter ζ. It uses a fixed number
of residual evaluations (`options.maxiter` + 5) and no data-dependent control
flow when `options.forced_fixed_iters` is true: every point performs identical
work, so warps execute uniformly.

# Stage 1: branch detection and bracketing (5 evaluations)
The residual at neutral stability is `f(0) = -Ri_b_state` (the theoretical
bulk Richardson number `Ri_b(0)` vanishes), so its sign indicates the stability
branch on which a root is expected: stable (`ζ > 0`) for `f(0) <= 0`, unstable
(`ζ < 0`) for `f(0) > 0`.

For a fixed surface state, this indication is exact: `Ri_b(ζ)` is monotonic with
`sign(Ri_b) = sign(ζ)`, so the root lies on the branch matching the sign
of the state Richardson number. With surface-state callbacks
(`update_T_sfc`/`update_q_vap_sfc`), however, `Ri_b_state` itself varies with
ζ, and in transitional (near-neutral) conditions, its sign can differ between
the neutral evaluation and evaluations on the branch; therefore, the root can lie
on the opposite branch from what `f(0)` indicates. To cover this, the residual is
probed at `ζ = ±1` on *both* branches, and at `|ζ| = 10, ζ_max` on the
indicated branch (with a stability cap in `(10, ζ_max)`, the stable mid probe lies at
the cap). The bracketing interval is selected from the sign changes in
priority order, innermost first: `(0, ±1)` on the indicated branch, `(0, ∓1)`
on the opposite branch, then `(±1, ±10)` and `(±10, ±ζ_max)` on the indicated
branch. (For a fixed surface state, the opposite-branch interval can never bracket, 
so this probe changes nothing in callback-free solves; an opposite-branch root 
at `|ζ| > 1` would require the callbacks to swing the state Richardson number 
by O(1) along the branch and is not searched for.)

If no probed interval brackets a sign change, no root exists within the
physical range (e.g., supercritical `Ri_b`, where the state is more stable
than the universal functions can support), and the solve saturates at the
indicated branch limit; this preserves the expected stability regime with
(near-)minimal fluxes.

With a stability cap (`ζ_cap !== nothing`), the theoretical `Ri_b` is linear in `ζ`
beyond the cap, so a stable root always exists, but it can exceed `ζ_max` (strong
stratification at low wind speed). The far stable probe is then moved from `ζ_max` to
twice the root extrapolated from the probes at `ζ = 0` and the mid probe, which lies at
or beyond the cap (exact for a fixed surface state), if that extrapolated root exceeds
`ζ_max` (see `monin_obukhov_far_probe`).

# Stage 2: fixed-count refinement (`options.maxiter` evaluations)
The refinement is delegated to RootSolvers' `RegulaFalsiMethod` (safeguarded
regula falsi, Illinois variant), passing the stage-1 bracket with its
already-evaluated endpoint residuals so that no residual evaluation is
repeated. The bracket is preserved at every step, so iterates are bounded by
construction. In the saturated (no-root) case, the refinement runs on the
outermost same-sign interval (which RootSolvers rejects without iterating),
and its result is discarded by the final `ifelse`.

When `options.forced_fixed_iters` is true, `RootSolvers.NoTolerance` runs
exactly `maxiter` iterations with no data-dependent early exit. Otherwise,
`RootSolvers.RelativeOrAbsoluteSolutionTolerance(rtol, tol)` allows an early
exit once the step between iterates satisfies the tolerances. In both modes,
the returned root is sharpened by a final interpolation of the last bracket
(`RootSolvers.TwoPointSolution`), with no further residual evaluation.

Returns `(ζ, converged)`. `converged` is `true` when a sign change was found
and either the solver's early-exit criterion fired (tolerance-checked mode),
the final bracket width satisfies the tolerances, or the step from the last
iterate to the final interpolant (the step-between-iterates criterion of the
tolerance-checked mode, evaluated once more) satisfies the tolerances. The
bracket width alone is not a reliable criterion for regula falsi, where one
endpoint can stay fixed (e.g., beyond a stability cap, where the residual is
linear in ζ). The saturated case reports `false`. This flag is meaningful
regardless of the `forced_fixed_iters` setting.
"""
function solve_stability_param(
    root_function::F,
    ζ_max::FT,
    options::SolverOptions,
    ζ_cap = nothing,
) where {F, FT}
    # Stage 1: branch detection and bracketing. The bracket is selected
    # innermost first; for a fixed surface state the branch indication is exact,
    # while callbacks make it a heuristic (see the docstring and `monin_obukhov_bracket`).
    r0 = root_function(zero(FT))
    p1, m1, p2, p3 = monin_obukhov_probe_points(r0, ζ_max, ζ_cap)
    r1 = root_function(p1)
    rm1 = root_function(m1)
    r2 = root_function(p2)
    p3 = monin_obukhov_far_probe(ζ_cap, p3, p2, r0, r2)
    r3 = root_function(p3)
    bracketed, a, fa, b, fb = monin_obukhov_bracket(r0, r1, rm1, r2, r3, p1, m1, p2, p3)

    # Stage 2: fixed-count safeguarded refinement, delegated to RootSolvers'
    # regula falsi (Illinois variant with a bisection fallback). The bracket
    # endpoints are passed pre-evaluated, so no residual evaluation is repeated
    # and the total count stays `5 + maxiter`. `TwoPointSolution` returns the
    # final bracket state, from which the convergence flag and a sharpened root
    # are computed.
    sol = if options.forced_fixed_iters
        # No data-dependent early exit: exactly `maxiter` iterations per point
        RS.find_zero(
            root_function,
            RS.RegulaFalsiMethod,
            a,
            b,
            fa,
            fb,
            RS.TwoPointSolution(),
            RS.NoTolerance(),
            options.maxiter,
        )
    else
        # Tolerance-checked (CPU) mode: early exit on the step between iterates
        RS.find_zero(
            root_function,
            RS.RegulaFalsiMethod,
            a,
            b,
            fa,
            fb,
            RS.TwoPointSolution(),
            RS.RelativeOrAbsoluteSolutionTolerance(options.rtol, options.tol),
            options.maxiter,
        )
    end

    # Final interpolant + convergence (shared helper). The bracket residuals may
    # be Illinois-damped (halved), which preserves their signs and hence the
    # interpolant's validity. `sol.converged` is the solver's early-exit flag
    # (tolerance-checked mode); the helper ORs it with the final bracket-width
    # test and ANDs with `bracketed`.
    ζ, converged = monin_obukhov_finalize(
        sol.x0, sol.x1, sol.y0, sol.y1, sol.root, bracketed, sol.converged, p3, options,
    )
    return ζ, converged
end

"""
    solve_stability_param_cb(
        param_set, inputs, scheme, thermo_params,
        ζ_max, options, T_sfc_init, q_vap_init,
    )

Variant of [`solve_stability_param`](@ref) for the surface-state-callback
path. Performs identical bracketing and Illinois regula falsi refinement, but carries
`T_sfc_iter` and `q_vap_iter` as stack-allocated locals between residual
evaluations, so all values remain `isbits` and the function compiles inside GPU kernels.

Returns `(ζ, converged, T_sfc_final, q_vap_final)`. The returned surface-state
values are from the last residual evaluation; `solve_monin_obukhov` starts the final
surface-state evaluation at `ζ` from them.
"""
function solve_stability_param_cb(
    param_set,
    inputs,
    scheme,
    thermo_params,
    ζ_max,
    options::SolverOptions,
    T_sfc_init,
    q_vap_init,
)
    # Evaluate residual at ζ, advancing the surface-state guess as a plain local
    function eval_cb(ζ, T_sfc, q_vap)
        evaluate_monin_obukhov_residual(
            param_set,
            with_sfc_guesses(inputs, T_sfc, q_vap),
            scheme, thermo_params,
            ζ, T_sfc, q_vap,
        )
    end

    # Stage 1: branch detection and bracketing — same 5 probes as
    # solve_stability_param (shared helpers), with the surface state threaded
    # sequentially through each evaluation.
    ζ_cap = get(inputs, :ζ_cap, nothing)
    r0, T_curr, q_curr = eval_cb(zero(ζ_max), T_sfc_init, q_vap_init)
    p1, m1, p2, p3 = monin_obukhov_probe_points(r0, ζ_max, ζ_cap)

    r1, T_curr, q_curr = eval_cb(p1, T_curr, q_curr)
    rm1, T_curr, q_curr = eval_cb(m1, T_curr, q_curr)
    r2, T_curr, q_curr = eval_cb(p2, T_curr, q_curr)
    p3 = monin_obukhov_far_probe(ζ_cap, p3, p2, r0, r2)
    r3, T_curr, q_curr = eval_cb(p3, T_curr, q_curr)

    # Save the surface state after the last bracketing probe. In the no-root
    # (supercritical) case the refinement loop runs on a same-sign interval and
    # its state advances are discarded; we return this saved state instead.
    T_p3 = T_curr
    q_p3 = q_curr

    bracketed, a, fa, b, fb = monin_obukhov_bracket(r0, r1, rm1, r2, r3, p1, m1, p2, p3)

    # Stage 2: Illinois regula falsi, inlined so T_curr/q_curr thread as plain locals.
    # Matches RootSolvers' _find_zero_bracketed/_regula_falsi_y_update exactly:
    # conditional halving (only when the same endpoint was retained on the previous step)
    # and a bisection fallback when the bracket is nearly flat.
    c = a
    lastside = 0  # +1 = b moved last, -1 = a moved last
    solver_converged = false  # inlined-loop analogue of RootSolvers' sol.converged
    for _ in 1:options.maxiter
        # Regula falsi interpolant with bisection fallback for flat brackets
        c = ifelse(
            abs(fb - fa) < 100 * eps(fb),
            a + (b - a) / 2,
            (a * fb - b * fa) / (fb - fa),
        )
        fc, T_curr, q_curr = eval_cb(c, T_curr, q_curr)

        # is_neg: root is between a and c → b moves to c
        is_neg = fc * fa < zero(fc)  # strict, matching RootSolvers

        # Illinois y-update: halve only when same endpoint retained twice in a row
        fa_next = ifelse(is_neg, ifelse(lastside == +1, fa / 2, fa), fc)
        fb_next = ifelse(is_neg, fc, ifelse(lastside == -1, fb / 2, fb))
        a = ifelse(is_neg, a, c)
        b = ifelse(is_neg, c, b)
        fa = fa_next
        fb = fb_next
        lastside = ifelse(is_neg, +1, -1)

        if !options.forced_fixed_iters
            width = abs(b - a)
            if width < options.tol || width < options.rtol * abs(c)
                solver_converged = true
                break
            end
        end
    end

    # Final interpolant + convergence (shared helper). The last evaluated point
    # `c` is the fallback when the interpolant falls outside the bracket. Passing
    # `solver_converged` gives this path the same convergence flag as the
    # callback-free path's `sol.converged` (see `monin_obukhov_finalize`).
    ζ, converged =
        monin_obukhov_finalize(a, b, fa, fb, c, bracketed, solver_converged, p3, options)
    # In the no-root case, discard the refinement loop's state (computed on a
    # same-sign interval) and return the state from the saturated probe at p3.
    T_final = ifelse(bracketed, T_curr, T_p3)
    q_final = ifelse(bracketed, q_curr, q_p3)
    return ζ, converged, T_final, q_final
end

"""
    solve_monin_obukhov(param_set, inputs, scheme, options)

Solves the Monin-Obukhov Similarity Theory (MOST) equations for the surface fluxes.
Iterates to find the stability parameter `ζ` that satisfies the
surface layer profiles and surface balance equations. Convergence is controlled
by `options.maxiter` and `options.tol`. If `options.forced_fixed_iters` is true,
ignores tolerance and iterates for exactly `maxiter`.

The ζ-iteration is performed by the internal `solve_stability_param`, a
fixed-evaluation-count and branchless bracketed solve suitable for GPU execution:
it detects the stability branch from the residual at neutral stability, brackets
the root with log-spaced probes within the physical range `|ζ| <= ζ_max = 100`, and refines
it with a fixed number of safeguarded regula falsi iterations. When no
root exists in the physical range (supercritical `Ri_b`), `ζ` saturates at the
limit of the appropriate stability branch (± ζ_max) and `converged = false` is reported.
With a stability cap within the physical range, a stable root always exists; if it lies
beyond `ζ_max`, the far probe is extended to bracket it (see `solve_stability_param`).
"""
function solve_monin_obukhov(
    param_set::APS,
    inputs,
    scheme,
    options::SolverOptions,
)
    FT = eltype(param_set)
    thermo_params = SFP.thermodynamics_params(param_set)

    # Physical limit for |ζ|. For supercritical Ri_b (e.g., very stable
    # stratification), no solution exists within this limit (e.g., for
    # Businger profiles, whose Ri_b(ζ) saturates at a critical value), and the
    # solve saturates at the limit of the appropriate stability branch.
    ζ_max = FT(100)

    # Numerical value of the stability cap (if any) and the virtual potential
    # temperature of the interior air, constant during the solve
    inputs = with_stability_cap(inputs, param_set, scheme)
    inputs = with_interior_virtual_pottemp(inputs, param_set)

    if has_sfc_callbacks(inputs)
        # Callback path: inline Illinois loop carries T_sfc/q_vap as stack locals
        # so all values remain isbits and the solve compiles inside GPU kernels.
        ζ_final, converged, T_sfc_guess, q_vap_sfc_guess = solve_stability_param_cb(
            param_set,
            inputs,
            scheme,
            thermo_params,
            ζ_max,
            options,
            safe_T_sfc_guess(inputs),
            safe_q_vap_sfc_guess(inputs),
        )
        inputs = with_sfc_guesses(inputs, T_sfc_guess, q_vap_sfc_guess)
    else
        root_function = ResidualFunction(param_set, inputs, scheme, thermo_params)
        ζ_final, converged =
            solve_stability_param(root_function, ζ_max, options, inputs.ζ_cap)
        T_sfc_guess = safe_T_sfc_guess(inputs)
        q_vap_sfc_guess = safe_q_vap_sfc_guess(inputs)
    end

    # Surface state at ζ_final (updated by the callbacks when present), with
    # the profile coefficients at ζ_final stored in `inputs`
    inputs, state = solver_surface_state(
        param_set,
        inputs,
        scheme,
        thermo_params,
        ζ_final,
        T_sfc_guess,
        q_vap_sfc_guess,
    )
    (; u_star, z0m, z0h, ρ_sfc) = state
    T_sfc_val = state.T
    q_vap_sfc_val = state.q

    # Consistent gustiness/fluxes
    b_flux = buoyancy_flux(param_set, ζ_final, u_star, inputs)

    # Use input coefficients if available, otherwise use MOST-derived ones (with RSL)
    # Exchange coefficients at the capped stability parameter (the returned ζ_final
    # and L_MO are the uncapped values, consistent with the computed fluxes)
    Δz_eff = effective_height(param_set, inputs)
    ΔU = windspeed(inputs, param_set, b_flux)
    ΔU_safe = max(ΔU, eps(typeof(ΔU)))
    ζ_capped = capped_stability(inputs, ζ_final)
    ϕ_m = physical_scale_coeff(
        param_set,
        inputs,
        scheme,
        ζ_final,
        z0m,
        UF.MomentumTransport(),
    )
    ϕ_h = physical_scale_coeff(param_set, inputs, scheme, ζ_final, z0h, UF.HeatTransport())
    Cd =
        inputs.Cd !== nothing ? inputs.Cd :
        inputs.ustar !== nothing ? (inputs.ustar / ΔU_safe)^2 : ϕ_m^2
    Ch = inputs.Ch !== nothing ? inputs.Ch : ϕ_m * ϕ_h

    (shf, lhf, E, ρτxz, ρτyz) = compute_flux_components(
        param_set, inputs, Ch, Cd, T_sfc_val, q_vap_sfc_val, ρ_sfc, b_flux,
    )

    g_h = Ch * ΔU_safe
    L_MO = obukhov_length(param_set, u_star, b_flux)
    L_eff = effective_obukhov_length(inputs, ζ_final, Δz_eff, L_MO)

    return SurfaceFluxConditions(
        shf, lhf, E,
        ρτxz, ρτyz,
        u_star, ζ_final, Cd, g_h,
        T_sfc_val, q_vap_sfc_val,
        L_MO, L_eff, ζ_capped,
        converged,
    )
end

# ------------------------------------------------------------------------------
# Deprecations
# ------------------------------------------------------------------------------

# `u_variance` was renamed to `surface_tke` (it returns the surface-layer TKE, not the
# streamwise variance σ_u²). `Base.@deprecate` forwards `u_variance` to `surface_tke` and
# re-exports it, so existing `using SurfaceFluxes; u_variance(...)` keeps working (with a
# deprecation warning under `--depwarn=yes`).
Base.@deprecate u_variance surface_tke

end # module
