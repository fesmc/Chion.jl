"""
Output specifications of a `Simulation`: which variables are written, at which frequency,
how they are aggregated in space, and where.

    Output("smb_monthly.nc"; variables=[:surface_smb, :melt], frequency=:monthly)
    Output("budget.csv"; variables=:budget, frequency=:yearly, aggregate=:area_sum)
    Output("firn.nc"; variables=[:density_profile], frequency=Month(6), depths=0:0.5:20)

Fluxes (melt, runoff, …) are period totals, rates (latent heat flux) are period means, and state
variables are period means (`kind=:mean`, default) or values at the end of the period
(`kind=:snapshot`). Layered and depth-profile variables are always snapshots.
"""

# ---------------------------------------------------------------------------
# Variable catalogue
# ---------------------------------------------------------------------------

"""
`class`:    `:flux` (period total of a cumulative counter or of the forcing), `:rate` (period mean
            of an integrated counter), or `:state`.
`quantity`: what an area sum means: `:mass` (kg m⁻² → Gt), `:fraction` (→ km²), `:length`
            (m → km³), or `:intensive` (area-weighted mean instead of a sum).
`shape`:    `:column`, `:layer` (snow layers), `:substrate` (ice-substrate layers), or `:depth`
            (profile on the output depths).
"""
struct OutputVariable
    name::Symbol
    class::Symbol
    quantity::Symbol
    shape::Symbol
    units::String
    long_name::String
end

const _CHION_OUTPUT_VARIABLES = Dict{Symbol, OutputVariable}(v.name => v for v in (
    OutputVariable(:surface_smb, :flux, :mass, :column, "kg m-2", "Surface mass balance (precipitation − runoff + vapour exchange)"),
    OutputVariable(:smb_ice, :flux, :mass, :column, "kg m-2", "Net mass forcing to the ice sheet"),
    OutputVariable(:melt, :flux, :mass, :column, "kg m-2", "Melt"),
    OutputVariable(:runoff, :flux, :mass, :column, "kg m-2", "Runoff"),
    OutputVariable(:refreezing, :flux, :mass, :column, "kg m-2", "Refreezing"),
    OutputVariable(:sublimation, :flux, :mass, :column, "kg m-2", "Sublimation"),
    OutputVariable(:vapor_mass, :flux, :mass, :column, "kg m-2", "Net vapour exchange (deposition − sublimation − evaporation)"),
    OutputVariable(:precipitation, :flux, :mass, :column, "kg m-2", "Precipitation"),
    OutputVariable(:snowfall, :flux, :mass, :column, "kg m-2", "Snowfall"),
    OutputVariable(:rainfall, :flux, :mass, :column, "kg m-2", "Rainfall"),
    OutputVariable(:latent_heat_flux, :rate, :intensive, :column, "W m-2", "Turbulent latent heat flux"),
    OutputVariable(:shortwave_down, :rate, :intensive, :column, "W m-2", "Shortwave down"),
    OutputVariable(:shortwave_net, :rate, :intensive, :column, "W m-2", "Absorbed shortwave"),
    OutputVariable(:longwave_down, :rate, :intensive, :column, "W m-2", "Longwave down"),
    OutputVariable(:longwave_net, :rate, :intensive, :column, "W m-2", "Net longwave"),
    OutputVariable(:sensible_heat_flux, :rate, :intensive, :column, "W m-2", "Turbulent sensible heat flux"),
    OutputVariable(:rain_heat_flux, :rate, :intensive, :column, "W m-2", "Heat of rain"),
    OutputVariable(:albedo, :state, :intensive, :column, "1", "Surface albedo"),
    OutputVariable(:Tsrf, :state, :intensive, :column, "K", "Surface temperature"),
    OutputVariable(:snow_age_days, :state, :intensive, :column, "day", "Time since the latest snowfall"),
    OutputVariable(:swe, :state, :mass, :column, "kg m-2", "Snow water equivalent (solid and liquid)"),
    OutputVariable(:snow_mass, :state, :mass, :column, "kg m-2", "Solid snow and firn mass"),
    OutputVariable(:liquid_water, :state, :mass, :column, "kg m-2", "Liquid water in the snowpack"),
    OutputVariable(:thickness, :state, :intensive, :column, "m", "Snow and firn depth"),
    OutputVariable(:bulk_density, :state, :intensive, :column, "kg m-3", "Bulk density of snow and firn"),
    OutputVariable(:firn_air_content, :state, :length, :column, "m", "Firn air content"),
    OutputVariable(:snow_cover, :state, :fraction, :column, "1", "Snow cover (SWE at or above the threshold)"),
    OutputVariable(:mass_base, :state, :mass, :column, "kg m-2", "Firn mass exported to the ice below"),
    OutputVariable(:N, :state, :intensive, :column, "1", "Number of snow layers"),
    OutputVariable(:mass, :state, :mass, :layer, "kg m-2", "Layer solid mass"),
    OutputVariable(:mass_w, :state, :mass, :layer, "kg m-2", "Layer liquid water"),
    OutputVariable(:density, :state, :intensive, :layer, "kg m-3", "Layer density"),
    OutputVariable(:temperature, :state, :intensive, :layer, "K", "Layer temperature"),
    OutputVariable(:ice_temperature, :state, :intensive, :substrate, "K", "Ice-substrate layer temperature"),
    OutputVariable(:density_profile, :state, :intensive, :depth, "kg m-3", "Density on depth bins (ice below the firn)"),
    OutputVariable(:temperature_profile, :state, :intensive, :depth, "K", "Temperature at the output depths"),
))

"""Variable selections accepted in place of a list."""
const _OUTPUT_VARIABLE_GROUPS = Dict{Symbol, Vector{Symbol}}(
    :budget => [:surface_smb, :precipitation, :melt, :runoff, :refreezing, :vapor_mass],
    :monthly => collect(MONTHLY_OUTPUT_VARS),
    :default => [:surface_smb, :melt, :runoff, :refreezing, :swe, :albedo],
    :snow => [:swe, :thickness, :snow_cover],
    :firn => [:density_profile, :temperature_profile],
)

# PDD and ITM: their state vectors, with the cumulative ones as fluxes.
const _CUMULATIVE_VECTOR_FIELDS = (:smb_ice, :runoff, :pdd_sum, :smb_cum, :melt_cum, :runoff_cum, :refreezing_cum)
function _vector_model_variable(model, name::Symbol)
    state_fields = output_variables(model)
    name in state_fields || error("`$name` is not an output variable of $(nameof(typeof(model))); " *
        "available: $(join(string.(state_fields), ", ")).")
    meta = get(NETCDF_METADATA, name, OutputMetadata(String(name), String(name), ""))
    class = name in _CUMULATIVE_VECTOR_FIELDS ? :flux : :state
    quantity = meta.units in ("mmWE", "kg m-2") ? :mass : :intensive
    return OutputVariable(name, class, quantity, :column, meta.units, meta.long_name)
end

output_variable(::ChionModel, name::Symbol) = get(_CHION_OUTPUT_VARIABLES, name) do
    error("Unknown output variable `$name`. Available: $(join(sort(string.(collect(keys(_CHION_OUTPUT_VARIABLES)))), ", ")) " *
          "or a group ($(join(string.(collect(keys(_OUTPUT_VARIABLE_GROUPS))), ", "))).")
end
# Forcing totals and the surface mass balance (precipitation − runoff) for every model; ITM's
# instantaneous runoff, melt and refreezing are written as period totals of its cumulative fields.
const _ANY_MODEL_FLUXES = (:precipitation, :snowfall, :rainfall, :surface_smb)
function output_variable(model::AbstractSnowModel, name::Symbol)
    name in _ANY_MODEL_FLUXES && return _CHION_OUTPUT_VARIABLES[name]
    model isa ITMModel && name in (:runoff, :melt, :refreezing) && return _CHION_OUTPUT_VARIABLES[name]
    model isa PDDModel && name == :runoff && return _CHION_OUTPUT_VARIABLES[name]
    return _vector_model_variable(model, name)
end

"""All output variables of `model`, for documentation and error messages."""
available_output_variables(::ChionModel) = sort(collect(keys(_CHION_OUTPUT_VARIABLES)))
available_output_variables(model::AbstractSnowModel) = unique([_ANY_MODEL_FLUXES..., output_variables(model)...])

function _expand_variables(spec)
    names = spec isa Symbol || spec isa AbstractString ? [Symbol(spec)] : Symbol.(collect(spec))
    out = Symbol[]
    for n in names
        append!(out, get(_OUTPUT_VARIABLE_GROUPS, n, [n]))
    end
    return unique(out)
end

# ---------------------------------------------------------------------------
# Output choices: names in keywords and TOML are converted once, in `Output`
# ---------------------------------------------------------------------------

"""Abstract supertype of the period of an [`Output`](@ref): [`EveryStep`](@ref), [`Daily`](@ref),
[`Monthly`](@ref), [`Yearly`](@ref) or [`Every`](@ref)`(period)`, aligned to the calendar."""
abstract type AbstractOutputFrequency end
"""$(TYPEDEF)

One record per forcing step (`frequency = :step`)."""
struct EveryStep <: AbstractOutputFrequency end
"""$(TYPEDEF)

One record per calendar day (`frequency = :daily`)."""
struct Daily <: AbstractOutputFrequency end
"""$(TYPEDEF)

One record per calendar month (`frequency = :monthly`)."""
struct Monthly <: AbstractOutputFrequency end
"""$(TYPEDEF)

One record per calendar year (`frequency = :yearly`)."""
struct Yearly <: AbstractOutputFrequency end
"""
$(TYPEDEF)

One record per `period` (a `Dates.Period` such as `Month(6)`), aligned to the calendar: months from
January, days from 1970-01-01.

# Fields
$(TYPEDFIELDS)
"""
struct Every{P <: Dates.Period} <: AbstractOutputFrequency
    "length of the period"
    period::P
    Every(period::P) where {P <: Dates.Period} =
        Dates.value(period) > 0 ? new{P}(period) : throw(ArgumentError("Output frequency must be positive."))
end

"""Abstract supertype of the spatial aggregation of an [`Output`](@ref): [`Columns`](@ref),
[`AreaSum`](@ref) or [`AreaMean`](@ref)."""
abstract type AbstractAggregation end
"""$(TYPEDEF)

One value per column, on the x–y grid when the grid has coordinates (`aggregate = :columns`)."""
struct Columns <: AbstractAggregation end
"""$(TYPEDEF)

Area sums: mass in Gt, snow cover in km², firn air content in km³, intensive variables as
area-weighted means (`aggregate = :area_sum`)."""
struct AreaSum <: AbstractAggregation end
"""$(TYPEDEF)

Area-weighted means of every variable (`aggregate = :area_mean`)."""
struct AreaMean <: AbstractAggregation end

"""Abstract supertype of how an [`Output`](@ref) records state variables: [`Mean`](@ref) or
[`Snapshot`](@ref)."""
abstract type AbstractOutputKind end
"""$(TYPEDEF)

Period means of the state variables (`kind = :mean`)."""
struct Mean <: AbstractOutputKind end
"""$(TYPEDEF)

State variables at the end of the period (`kind = :snapshot`)."""
struct Snapshot <: AbstractOutputKind end

abstract type AbstractOutputFormat end
"""NetCDF file (`.nc`)."""
struct NetCDFFormat <: AbstractOutputFormat end
"""Comma-separated text file (`.csv`)."""
struct CSVFormat <: AbstractOutputFormat end

const _OUTPUT_FREQUENCIES = (step = EveryStep(), daily = Daily(), monthly = Monthly(), yearly = Yearly())
const _AGGREGATIONS = (columns = Columns(), area_sum = AreaSum(), area_mean = AreaMean())
const _OUTPUT_KINDS = (mean = Mean(), snapshot = Snapshot())
const _OUTPUT_FORMATS = (; Symbol(".nc") => NetCDFFormat(), Symbol(".csv") => CSVFormat())

function _output_choice(table::NamedTuple, value::Union{Symbol, AbstractString}, what)
    name = Symbol(lowercase(String(value)))
    haskey(table, name) || throw(ArgumentError("Unknown output $what \"$value\"; use $(join(keys(table), ", "))."))
    return table[name]
end
_output_frequency(f::AbstractOutputFrequency) = f
_output_frequency(f::Dates.Period) = Every(f)
_output_frequency(f::Union{Symbol, AbstractString}) = _output_choice(_OUTPUT_FREQUENCIES, f, "frequency")
_output_frequency(f) = throw(ArgumentError("Unsupported output frequency $f."))
_aggregation(a::AbstractAggregation) = a
_aggregation(a::Union{Symbol, AbstractString}) = _output_choice(_AGGREGATIONS, a, "aggregation")
_output_kind(k::AbstractOutputKind) = k
_output_kind(k::Union{Symbol, AbstractString}) = _output_choice(_OUTPUT_KINDS, k, "kind")

# The names of the choices, written into the NetCDF attributes.
_label(choice) = String(only(name for (name, value) in pairs(_choice_table(choice)) if value === choice))
_label(f::Every) = string(f.period)
_choice_table(::AbstractOutputFrequency) = _OUTPUT_FREQUENCIES
_choice_table(::AbstractAggregation) = _AGGREGATIONS
_choice_table(::AbstractOutputKind) = _OUTPUT_KINDS

# Traits of the choices.
_per_column(::Columns) = true
_per_column(::AbstractAggregation) = false
_records_means(::Mean) = true
_records_means(::Snapshot) = false

# ---------------------------------------------------------------------------
# Output specification
# ---------------------------------------------------------------------------

struct Output{F <: AbstractOutputFrequency, A <: AbstractAggregation, K <: AbstractOutputKind,
        W <: AbstractOutputFormat}
    path::String
    variables::Vector{Symbol}
    frequency::F
    aggregate::A
    kind::K
    format::W
    period::Union{Nothing, Tuple{DateTime, DateTime}}
    regions::Any              # nothing or NamedTuple of masks
    area::Union{Nothing, Vector{Float64}}
    depths::Vector{Float64}
    snow_cover_threshold::Float64
    columns::Union{Nothing, UnitRange{Int}}   # nothing (all) or the recorded columns
    grid::Union{Nothing, Grid}                # grid of `columns`
end

"""
    Output(path; variables=:default, frequency=:monthly, aggregate=:columns, kind=:mean,
           period=nothing, regions=nothing, area=nothing, depths=0:0.5:20, snow_cover_threshold=5.0,
           columns=nothing, grid=nothing)

- `path`: `.nc` (NetCDF) or `.csv` (only for area-aggregated output or a single column).
- `variables`: a list of names or a group (`:budget`, `:monthly`, `:default`, `:snow`, `:firn`);
  see `available_output_variables(model)`.
- `frequency`: `:step`, `:daily`, `:monthly`, `:yearly`, or a period such as `Day(5)`, `Month(6)`
  (or the types `EveryStep()`, `Daily()`, `Monthly()`, `Yearly()`, `Every(Month(6))`).
  Periods are aligned to the calendar (months from January, days from 1970-01-01).
- `aggregate`: `:columns` (one value per column, on the x–y grid when the grid has coordinates),
  `:area_sum` (mass fluxes and stores in Gt, snow cover in km², firn air content in km³,
  intensive variables as area-weighted means) or `:area_mean` (all area-weighted means).
- `kind`: `:mean` (period mean) or `:snapshot` (end of period) for state variables (or `Mean()`,
  `Snapshot()`); `aggregate` also takes `Columns()`, `AreaSum()`, `AreaMean()`.
- `period`: `(first, last)` years or dates; records outside are not written.
- `regions`: for area aggregation, a NamedTuple of masks (column vectors or y–x matrices),
  e.g. `(eurasia=mask1, north_america=mask2)`; default all columns.
- `area`: column areas in km² (default: from the forcing, e.g. MAR `AREA`).
- `depths`: bin edges (m) of `:density_profile` and depths of `:temperature_profile`.
- `columns`: record only these columns of the domain (a unit range), e.g. one member of an
  ensemble run side by side; `grid` is their `Grid` (default: no spatial coordinates),
  and `regions` and `area` refer to them.
"""
function Output(
    path::AbstractString;
    variables=:default,
    frequency=:monthly,
    aggregate=:columns,
    kind=:mean,
    period=nothing,
    regions=nothing,
    area=nothing,
    depths=0.0:0.5:20.0,
    snow_cover_threshold::Real=5.0,
    columns=nothing,
    grid=nothing,
)
    ext = Symbol(lowercase(splitext(path)[2]))
    haskey(_OUTPUT_FORMATS, ext) || throw(ArgumentError("Output path must end in .nc or .csv: $path"))
    format = _OUTPUT_FORMATS[ext]
    frequency = _output_frequency(frequency)
    aggregate = _aggregation(aggregate)
    kind = _output_kind(kind)
    !isnothing(regions) && _per_column(aggregate) && throw(ArgumentError("`regions` requires area aggregation."))
    cols = isnothing(columns) ? nothing : UnitRange{Int}(columns)
    isnothing(grid) || isnothing(cols) || ncols(grid) == length(cols) ||
        error("`grid` has $(ncols(grid)) columns for $(length(cols)) `columns`.")
    isnothing(grid) || !isnothing(cols) || error("`grid` requires `columns`.")
    return Output(String(path), _expand_variables(variables), frequency, aggregate, kind, format,
        _normalize_period(period), regions, isnothing(area) ? nothing : Float64.(collect(area)),
        Float64.(collect(depths)), Float64(snow_cover_threshold), cols, grid)
end

_normalize_period(::Nothing) = nothing
_normalize_period(p::AbstractRange{<:Integer}) = (DateTime(first(p)), DateTime(last(p) + 1) - Millisecond(1))
_normalize_period(p::Tuple{<:Integer, <:Integer}) = (DateTime(p[1]), DateTime(p[2] + 1) - Millisecond(1))
_normalize_period(p::Tuple) = (DateTime(p[1]), DateTime(p[2]))

"""Calendar bucket of time `t` (step `k`) for `frequency`; a period ends where the bucket changes."""
_bucket(::EveryStep, t::DateTime, k::Int) = k
_bucket(::Daily, t::DateTime, k::Int) = Dates.value(Date(t))
_bucket(::Monthly, t::DateTime, k::Int) = 12 * year(t) + month(t)
_bucket(::Yearly, t::DateTime, k::Int) = year(t)
_bucket(f::Every, t::DateTime, k::Int) = _bucket(f.period, t, k)
_bucket(f::Dates.Month, t::DateTime, k::Int) = (12 * year(t) + month(t) - 1) ÷ Dates.value(f)
_bucket(f::Dates.Year, t::DateTime, k::Int) = fld(year(t), Dates.value(f))
_bucket(f::Dates.Day, t::DateTime, k::Int) = fld(Dates.value(Date(t) - Date(1970)), Dates.value(f))
_bucket(f::Dates.Week, t::DateTime, k::Int) = fld(Dates.value(Date(t) - Date(1970)), 7 * Dates.value(f))
_bucket(f::Dates.Hour, t::DateTime, k::Int) = fld(Dates.value(t - DateTime(1970)), 3_600_000 * Dates.value(f))

# ---------------------------------------------------------------------------
# Accumulation on the backend
# ---------------------------------------------------------------------------

# The rates are the period means of the surface energy balance sums (`MONTHLY_FLUX_SUMS`).
const _COUNTER_OF = Dict(:smb_ice => :smb_ice, :melt => :melt, :runoff => :runoff, :refreezing => :refreezing,
    :sublimation => :sublimation, :vapor_mass => :vapor_mass, MONTHLY_FLUX_SUMS...)
const _FORCING_FLUXES = (:surface_smb, :precipitation, :snowfall, :rainfall)

"""The cumulative state field behind the flux `name` of `model`."""
_counter(::ChionModel, name::Symbol) = get(_COUNTER_OF, name, name)
_counter(::ITMModel, name::Symbol) = name in (:runoff, :melt, :refreezing) ? Symbol(name, :_cum) : name
_counter(::AbstractSnowModel, name::Symbol) = name

"""Cumulative vapour exchange, or zeros for models without it."""
_vapor_counter(state) = hasproperty(state, :vapor_mass) ? state.vapor_mass : zero(_runoff_counter_value(state))
_runoff_counter_value(state) = hasproperty(state, :runoff_cum) ? state.runoff_cum : state.runoff
const _DERIVED_COLUMN = (:swe, :snow_mass, :liquid_water, :thickness, :bulk_density, :firn_air_content, :snow_cover)

"""Per-column derived diagnostics of a `ChionState`, written into `out` (a NamedTuple of vectors)."""
@kernel function _derived_column_kernel!(out, fields, rho_ice, threshold)
    idx = @index(Global)
    @inbounds begin
        n = fields.N[idx]
        sample = out.swe[idx]
        solid = zero(sample); liquid = zero(sample); wet = zero(sample); thick = zero(sample); fac = zero(sample)
        for layer_index in 1:n
            m = fields.mass[layer_index, idx]
            w = fields.mass_w[layer_index, idx]
            rho = fields.density[layer_index, idx]
            solid += m
            liquid += w
            wet += m + w                      # summed per layer, as in the state diagnostics
            valid = (m > zero(m)) & (rho > EPS_TINY)
            safe = ifelse(valid, rho, one(rho))
            thick += ifelse(valid, m / safe, zero(m))
            fac += ifelse(valid, m / safe - m / rho_ice, zero(m))
        end
        out.swe[idx] = wet
        out.snow_mass[idx] = solid
        out.liquid_water[idx] = liquid
        out.thickness[idx] = thick
        out.bulk_density[idx] = ifelse(thick > EPS_TINY, solid / ifelse(thick > EPS_TINY, thick, one(thick)), zero(thick))
        out.firn_air_content[idx] = max(fac, zero(fac))
        out.snow_cover[idx] = ifelse(wet >= threshold, one(wet), zero(wet))
    end
end

mutable struct OutputRecorder
    spec::Output
    vars::Vector{OutputVariable}
    model::Any
    flux_prev::Dict{Symbol, Any}       # backend vectors: counters at the period start
    sums::Dict{Symbol, Any}            # backend vectors: Σ value·dt for :mean state variables
    rate_prev::Dict{Symbol, Any}
    precip::Dict{Symbol, Vector{Float64}}   # host: period totals of forcing fluxes (kg m⁻²)
    derived::Any                       # backend NamedTuple of derived-column buffers, or nothing
    days::Float64
    period_start::Union{Nothing, DateTime}
    last_time::Union{Nothing, DateTime}
    needs_every_step::Bool
    needs_host_state::Bool
    writer::Any
    records::Int
    area::Vector{Float64}
    regions::Vector{Pair{String, Vector{Bool}}}
    columns::UnitRange{Int}                 # recorded columns of the domain
end

_needs_derived(rec::OutputRecorder) = any(v -> v.name in _DERIVED_COLUMN, rec.vars)

function _derived_buffers(state, n)
    NF = eltype(state.runoff)
    return NamedTuple{_DERIVED_COLUMN}(ntuple(_ -> fill!(similar(state.runoff, NF, n), zero(NF)), length(_DERIVED_COLUMN)))
end

function _update_derived!(rec::OutputRecorder, state)
    rec.derived === nothing && return nothing
    # Allocate on the device of `state` (the buffers are first made from the host state).
    typeof(rec.derived.swe) == typeof(similar(state.runoff)) || (rec.derived = _derived_buffers(state, ncols(state)))
    launch!(_derived_column_kernel!, state.mass, ncols(state),
        rec.derived, get_fields(state), rec.model.params.rho_i, convert(eltype(state.runoff), rec.spec.snow_cover_threshold))
    return nothing
end

_column_source(rec::OutputRecorder, state, name::Symbol) =
    name in _DERIVED_COLUMN ? getfield(rec.derived, name) : getproperty(state, name)

function OutputRecorder(spec::Output, model, state, domain_grid, forcing_area, nc_meta)
    columns = something(spec.columns, 1:ncols(domain_grid))
    (first(columns) >= 1 && last(columns) <= ncols(domain_grid)) ||
        error("Output columns $columns lie outside the $(ncols(domain_grid)) columns of the domain.")
    grid = spec.columns === nothing ? domain_grid : something(spec.grid, Grid(length(columns)))
    forcing_area = forcing_area === nothing || spec.columns === nothing ? forcing_area : forcing_area[columns]
    vars = [output_variable(model, v) for v in spec.variables]
    model isa ChionModel || any(v -> v.shape != :column, vars) && error("Only column variables for $(nameof(typeof(model))).")
    if !_per_column(spec.aggregate)
        bad = filter(v -> v.shape != :column, vars)
        isempty(bad) || error("Layer and profile variables cannot be area-aggregated: $(join(string.(getfield.(bad, :name)), ", ")).")
    end
    ext = lowercase(splitext(spec.path)[2])
    spec.format === CSVFormat() && _per_column(spec.aggregate) && ncols(grid) > 1 &&
        error("CSV output needs area aggregation or a single column; use .nc for $(ncols(grid)) columns: $(spec.path)")
    ncol = ncols(grid)
    area = spec.area !== nothing ? spec.area : forcing_area !== nothing ? forcing_area :
        _per_column(spec.aggregate) ? ones(ncol) :
        error("Area aggregation needs column areas: pass `area` to the Output or provide them in the Forcing.")
    length(area) == ncol || error("`area` has $(length(area)) values for $ncol columns.")
    regions = _region_masks(spec.regions, grid, ncol)
    rec = OutputRecorder(spec, vars, model, Dict(), Dict(), Dict(), Dict(), nothing, 0.0, nothing, nothing,
        false, false, nothing, 0, area, regions, columns)
    for v in vars
        if v.class == :state && v.shape == :column && _records_means(spec.kind)
            rec.needs_every_step = true
        elseif v.shape in (:layer, :substrate, :depth)
            rec.needs_host_state = true
        end
    end
    model isa ChionModel && _needs_derived(rec) && (rec.derived = _derived_buffers(state, ncols(state)))   # whole domain
    rec.writer = _open_writer(spec, vars, grid, nc_meta, model, state, length(regions))
    return rec
end

function _region_masks(regions, grid, ncol)
    regions === nothing && return ["all" => trues(ncol)]
    out = Pair{String, Vector{Bool}}[]
    for (name, mask) in pairs(regions)
        push!(out, String(name) => _active_mask_vector(mask, grid, ncol))
    end
    return out
end

"""Start a new period at time `t` from the backend `state`."""
function _start_period!(rec::OutputRecorder, state, t::DateTime)
    for v in rec.vars
        if v.class == :flux && !(v.name in _FORCING_FLUXES)
            rec.flux_prev[v.name] = copy(getproperty(state, _counter(rec.model, v.name)))
        elseif v.class == :rate
            rec.rate_prev[v.name] = copy(getproperty(state, _COUNTER_OF[v.name]))
        end
        if v.name == :surface_smb
            rec.flux_prev[:runoff_for_smb] = copy(_runoff_counter_value(state))
            rec.flux_prev[:vapor_for_smb] = copy(_vapor_counter(state))
        end
        if v.class == :state && v.shape == :column && _records_means(rec.spec.kind)
            rec.sums[v.name] = fill!(similar(state.runoff, Float64, ncols(state)), 0.0)
        end
    end
    for v in rec.vars
        v.name in _FORCING_FLUXES && (rec.precip[v.name] = zeros(length(rec.columns)))
    end
    rec.days = 0.0
    rec.period_start = t
    return nothing
end

"""Add the forcing fluxes of the host forcing steps `ks` to the period totals."""
function _accumulate_forcing!(rec::OutputRecorder, forcing, ks, seconds_per_day)
    isempty(rec.precip) && return nothing
    sf, rf = forcing.snowfall_rate, forcing.rainfall_rate
    _is_device_array(sf) && return _accumulate_device_forcing!(rec, forcing, sf, rf, ks, seconds_per_day)
    for k in ks
        dt_seconds = Float64(forcing.dt_days[k]) * seconds_per_day
        for (name, acc) in rec.precip
            @inbounds for (i, c) in enumerate(rec.columns)
                s = sf[c, k]; r = rf[c, k]
                acc[i] += (name === :snowfall ? s : name === :rainfall ? r : s + r) * dt_seconds
            end
        end
    end
    return nothing
end

_is_device_array(x) = x isa DenseArray && !(x isa Array)

"""Forcing kept on a device (e.g. built there by the caller): sum the steps `ks` there, in Float64,
and copy one column vector per field to the host."""
function _accumulate_device_forcing!(rec::OutputRecorder, forcing, sf, rf, ks, seconds_per_day)
    dt = similar(sf, Float64, 1, length(ks))
    copyto!(dt, [Float64(forcing.dt_days[k]) * seconds_per_day for k in ks])
    period_sum(x) = Array(vec(sum(view(x, :, ks) .* dt; dims=2)))[rec.columns]
    s = any(name -> name !== :rainfall, keys(rec.precip)) ? period_sum(sf) : nothing
    r = any(name -> name !== :snowfall, keys(rec.precip)) ? period_sum(rf) : nothing
    for (name, acc) in rec.precip
        acc .+= name === :snowfall ? s : name === :rainfall ? r : s .+ r
    end
    return nothing
end

"""After one step of length `dt_days`: add the state means."""
function _accumulate_step!(rec::OutputRecorder, state, dt_days::Float64)
    rec.days += dt_days
    isempty(rec.sums) && return nothing
    _update_derived!(rec, state)
    for (name, acc) in rec.sums
        src = _column_source(rec, state, name)
        acc .+= _primal.(src) .* dt_days
    end
    return nothing
end

"""The recorded columns of a host column vector or `(level, column)` matrix."""
_recorded(rec::OutputRecorder, x::AbstractVector) = length(rec.columns) == length(x) ? x : x[rec.columns]
_recorded(rec::OutputRecorder, x::AbstractMatrix) = length(rec.columns) == size(x, 2) ? x : x[:, rec.columns]

"""Values of every variable for the period that ends now, as host `Float64` vectors (or matrices)
over the recorded columns."""
function _period_values(rec::OutputRecorder, state, host_state)
    out = Dict{Symbol, Any}()
    rec.needs_every_step || _update_derived!(rec, state)
    for v in rec.vars
        name = v.name
        if name == :surface_smb
            acc = rec.precip[:surface_smb]
            Δrunoff = _host_vector(_runoff_counter_value(state) .- rec.flux_prev[:runoff_for_smb])
            Δvapor = _host_vector(_vapor_counter(state) .- rec.flux_prev[:vapor_for_smb])
            out[name] = acc .- _recorded(rec, Δrunoff) .+ _recorded(rec, Δvapor)
            continue
        elseif name in (:precipitation, :snowfall, :rainfall)
            out[name] = copy(rec.precip[name])
            continue
        elseif v.class == :flux
            counter = _counter(rec.model, name)
            out[name] = _host_vector(getproperty(state, counter) .- rec.flux_prev[name])
        elseif v.class == :rate
            Δ = _host_vector(getproperty(state, _COUNTER_OF[name]) .- rec.rate_prev[name])
            out[name] = rec.days > 0 ? Δ ./ rec.days : zero(Δ)
        elseif v.shape == :column && _records_means(rec.spec.kind)
            out[name] = rec.days > 0 ? _host_vector(rec.sums[name]) ./ rec.days : _host_vector(_column_source(rec, state, name))
        elseif v.shape == :column
            out[name] = _host_vector(_column_source(rec, state, name); copy_array=true)
        elseif v.shape in (:layer, :substrate)
            out[name] = Float64.(_primal.(Array(getproperty(host_state, name))))   # (layer, column)
        elseif v.shape == :depth
            out[name] = _depth_profile(host_state, name, rec.spec.depths, rec.model)   # (depth, column)
        end
        out[name] = _recorded(rec, out[name])
    end
    return out
end

"""Density in the depth bins (edges `depths`) or temperature at the depths `depths`, per column."""
function _depth_profile(state::ChionState, name::Symbol, depths::Vector{Float64}, model)
    N = Array(state.N)
    m, ρ, T, Ti = (_primal.(Array(x)) for x in (state.mass, state.density, state.temperature, state.ice_temperature))
    rho_ice = Float64(_primal(model.params.rho_i))
    nsub = size(Ti, 1)
    sub_dz = [_primal(model.grid.layering.ice_substrate_top_thickness_m) * 2.0^(k - 1) for k in 1:nsub]
    ncol = length(N)
    nout = name == :density_profile ? length(depths) - 1 : length(depths)
    out = fill(NaN, nout, ncol)
    Threads.@threads for c in 1:ncol
        tops = Float64[]; dz = Float64[]; dens = Float64[]; tmp = Float64[]
        z = 0.0
        for l in 1:N[c]
            (m[l, c] > 0 && ρ[l, c] > 0) || continue
            h = m[l, c] / ρ[l, c]
            push!(tops, z); push!(dz, h); push!(dens, ρ[l, c]); push!(tmp, T[l, c]); z += h
        end
        for k in 1:nsub
            push!(tops, z); push!(dz, sub_dz[k]); push!(dens, rho_ice); push!(tmp, Ti[k, c]); z += sub_dz[k]
        end
        if name == :density_profile
            for b in 1:nout
                lo, hi = depths[b], depths[b + 1]
                num = 0.0; den = 0.0
                for i in eachindex(tops)
                    ov = max(0.0, min(hi, tops[i] + dz[i]) - max(lo, tops[i]))
                    num += ov * dens[i]; den += ov
                end
                out[b, c] = den >= hi - lo - 1e-9 ? num / den : den > 0 ? (num + (hi - lo - den) * rho_ice) / (hi - lo) : rho_ice
            end
        else
            isempty(tops) && continue
            mids = tops .+ dz ./ 2
            for (k, d) in enumerate(depths)
                d > last(tops) + last(dz) && continue
                i = searchsortedlast(mids, d)
                out[k, c] = i == 0 ? tmp[1] : i == length(mids) ? tmp[end] :
                    tmp[i] + (tmp[i + 1] - tmp[i]) * (d - mids[i]) / (mids[i + 1] - mids[i])
            end
        end
    end
    return out
end

"""Area aggregation of one column vector over every region."""
_aggregate(rec::OutputRecorder, v::OutputVariable, values::Vector{Float64}) =
    [_aggregate_region(rec.spec.aggregate, v, values[mask], rec.area[mask]) for (_, mask) in rec.regions]

# Area sums of extensive quantities in Gt, km³, km²; area-weighted means otherwise.
function _aggregate_region(::AreaSum, v::OutputVariable, values, area)
    v.quantity == :intensive && return _aggregate_region(AreaMean(), v, values, area)
    scale = v.quantity == :mass ? 1e-6 : v.quantity == :length ? 1e-3 : 1.0
    return sum(values .* area) * scale
end
_aggregate_region(::AbstractAggregation, v::OutputVariable, values, area) = sum(values .* area) / sum(area)

_aggregate_units(rec::OutputRecorder, v::OutputVariable) = _aggregate_units(rec.spec.aggregate, v)
_aggregate_units(::AbstractAggregation, v::OutputVariable) = v.units
function _aggregate_units(::AreaSum, v::OutputVariable)
    v.quantity == :mass && return "Gt"
    v.quantity == :fraction && return "km2"
    v.quantity == :length && return "km3"
    return v.units
end

"""Close the period that ends at `t_end` (time of the last step) and write one record."""
function _close_period!(rec::OutputRecorder, state, host_state, t_end::DateTime)
    t0 = rec.period_start
    inside = rec.spec.period === nothing || (rec.spec.period[1] <= t0 <= rec.spec.period[2])
    if inside
        values = _period_values(rec, state, host_state)
        rec.records += 1
        _write_record!(rec.writer, rec, values, t0, t_end, rec.records)
    end
    return nothing
end

# ---------------------------------------------------------------------------
# Writers
# ---------------------------------------------------------------------------

mutable struct CSVWriter
    io::IO
    columns::Vector{Tuple{Symbol, Int}}    # (variable, region index)
end

mutable struct NetCDFWriter
    ds::NCDataset
    handles::Dict{Symbol, Any}
    spatial::Bool
    is::Vector{Int}
    js::Vector{Int}
    nx::Int
    ny::Int
    aggregated::Bool
end

_column_label(rec_regions, v, r, units) =
    (length(rec_regions) == 1 ? String(v) : "$(v)_$(first(rec_regions[r]))") * " ($units)"

function _open_writer(spec::Output, vars, grid, nc_meta, model, state, nregions)
    mkpath(dirname(abspath(spec.path)))
    return _open_writer(spec.format, spec, vars, grid, nc_meta, model, state, nregions)
end

# The header is written with the first record (it needs the region names).
_open_writer(::CSVFormat, spec, vars, grid, nc_meta, model, state, nregions) =
    CSVWriter(open(spec.path, "w"), Tuple{Symbol, Int}[])

function _open_writer(::NetCDFFormat, spec, vars, grid, nc_meta, model, state, nregions)
    ds = NCDataset(spec.path, "c")
    defDim(ds, "time", Inf)
    tv = defVar(ds, "time", Float64, ("time",); attrib=Dict("standard_name" => "time", "units" => NETCDF_TIME_UNITS,
        "calendar" => "proleptic_gregorian", "axis" => "T", "bounds" => "time_bnds", "long_name" => "start of the period"))
    defDim(ds, "nv", 2)
    defVar(ds, "time_bnds", Float64, ("nv", "time"); attrib=Dict("units" => NETCDF_TIME_UNITS))
    for (k, v) in nc_meta
        ds.attrib[k] = v
    end
    ds.attrib["output_frequency"] = _label(spec.frequency)
    ds.attrib["output_aggregate"] = _label(spec.aggregate)
    ds.attrib["state_kind"] = _label(spec.kind)
    spatial = _per_column(spec.aggregate) && has_spatial_coords(grid)
    nx = spatial ? length(grid.x) : 0
    ny = spatial ? length(grid.y) : 0
    if _per_column(spec.aggregate)
        if spatial
            defDim(ds, "x", nx); defDim(ds, "y", ny)
            defVar(ds, "x", Float64.(grid.x), ("x",); attrib=Dict("long_name" => "x coordinate"))
            defVar(ds, "y", Float64.(grid.y), ("y",); attrib=Dict("long_name" => "y coordinate"))
            cdims = ("x", "y")
        else
            defDim(ds, "column", ncols(grid))
            cdims = ("column",)
        end
    else
        defDim(ds, "region", nregions)
        cdims = ("region",)
    end
    handles = Dict{Symbol, Any}()
    for v in vars
        dims = v.shape == :column ? (cdims..., "time") :
            v.shape == :layer ? (_ensure_dim!(ds, "layer", size(state.mass, 1)); (cdims..., "layer", "time")) :
            v.shape == :substrate ? (_ensure_dim!(ds, "substrate_layer", size(state.ice_temperature, 1)); (cdims..., "substrate_layer", "time")) :
            _depth_dims!(ds, v, spec.depths, cdims)
        units = _aggregate_units(spec.aggregate, v)
        handles[v.name] = defVar(ds, String(v.name), Float32, dims; fillvalue=NaN32,
            attrib=Dict("units" => units, "long_name" => v.long_name,
                "cell_methods" => "time: " * (v.class == :flux ? "sum" : v.class == :rate ? "mean" :
                    (v.shape == :column && _records_means(spec.kind)) ? "mean" : "point")))
    end
    return NetCDFWriter(ds, handles, spatial, spatial ? grid.is : Int[], spatial ? grid.js : Int[], nx, ny,
        !_per_column(spec.aggregate))
end

_ensure_dim!(ds, name, n) = haskey(ds.dim, name) || defDim(ds, name, n)

function _depth_dims!(ds, v, depths, cdims)
    if v.name == :density_profile
        if !haskey(ds.dim, "depth_bin")
            defDim(ds, "depth_bin", length(depths) - 1)
            defVar(ds, "depth_bin", (depths[1:end-1] .+ depths[2:end]) ./ 2, ("depth_bin",);
                attrib=Dict("units" => "m", "long_name" => "centre of the depth bin"))
        end
        return (cdims..., "depth_bin", "time")
    end
    if !haskey(ds.dim, "depth")
        defDim(ds, "depth", length(depths))
        defVar(ds, "depth", depths, ("depth",); attrib=Dict("units" => "m"))
    end
    return (cdims..., "depth", "time")
end

function _write_record!(w::CSVWriter, rec::OutputRecorder, values, t0, t1, r)
    if r == 1
        for v in rec.vars, k in eachindex(rec.regions)
            push!(w.columns, (v.name, k))
        end
        labels = [_column_label(rec.regions, v.name, k, _aggregate_units(rec, v)) for v in rec.vars for k in eachindex(rec.regions)]
        _per_column(rec.spec.aggregate) && (labels = [String(v.name) * " ($(v.units))" for v in rec.vars])
        println(w.io, join(vcat(["period_start", "period_end"], labels), ','))
    end
    fields = String[string(t0), string(t1)]
    for v in rec.vars
        x = values[v.name]
        vals = _per_column(rec.spec.aggregate) ? [x[1]] : _aggregate(rec, v, x)
        append!(fields, repr.(vals))
    end
    println(w.io, join(fields, ','))
    flush(w.io)
    return nothing
end

function _write_record!(w::NetCDFWriter, rec::OutputRecorder, values, t0, t1, r)
    w.ds["time"][r] = _netcdf_time_days(t0)
    w.ds["time_bnds"][:, r] = [_netcdf_time_days(t0), _netcdf_time_days(t1)]
    for v in rec.vars
        x = values[v.name]
        h = w.handles[v.name]
        if w.aggregated
            h[:, r] = Float32.(_aggregate(rec, v, x))
        elseif x isa AbstractVector
            if w.spatial
                grid = fill(NaN32, w.nx, w.ny)
                @inbounds for c in eachindex(w.is)
                    grid[w.is[c], w.js[c]] = Float32(x[c])
                end
                h[:, :, r] = grid
            else
                h[:, r] = Float32.(x)
            end
        else                                    # (level, column)
            nl = size(x, 1)
            if w.spatial
                grid = fill(NaN32, w.nx, w.ny, nl)
                @inbounds for c in eachindex(w.is), l in 1:nl
                    grid[w.is[c], w.js[c], l] = Float32(x[l, c])
                end
                h[:, :, :, r] = grid
            else
                h[:, :, r] = permutedims(Float32.(x), (2, 1))
            end
        end
    end
    return nothing
end

function _close_writer!(w::CSVWriter, status)
    close(w.io)
    return nothing
end

function _close_writer!(w::NetCDFWriter, status)
    w.ds.attrib["status"] = string(status)
    close(w.ds)
    return nothing
end
