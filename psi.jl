using PowerSimulations
using HydroPowerSimulations
using StorageSystemsSimulations
using PowerSystems
using PowerSystemCaseBuilder
using PowerNetworkMatrices
import Xpress_jll
ENV["XPRESS_JL_LIBRARY"] = Xpress_jll.libxprs
import Xpress
using JuMP
using Dates

import PowerSimulations as PSI
import PowerSystems as PSY

include(joinpath(@__DIR__, "power_load_growth.jl"))
include(joinpath(@__DIR__, "AC_branch_upgrades.jl"))
include(joinpath(@__DIR__, "headroom_report.jl"))

const RESULTS_LOG =
    joinpath(@__DIR__, "results_$(get(ENV, "SLURM_JOB_ID", "local")).log")
const SOLVER_LOG =
    joinpath(@__DIR__, "solver_$(get(ENV, "SLURM_JOB_ID", "local")).log")

const TRANSFORMER_TYPES = (
    PSY.Transformer2W,
    PSY.TapTransformer,
    PSY.PhaseShiftingTransformer,
    # PSY.Transformer3W,
    # PSY.PhaseShiftingTransformer3W,
)

function report(msg::AbstractString)
    line = "[$(Dates.format(Dates.now(), "yyyy-mm-dd HH:MM:SS"))] $(msg)"
    open(io -> println(io, line), RESULTS_LOG, "a")
    println(stdout, line)
    flush(stdout)
    return
end

###############################################################################
# Daa preparation

# Line is above threshold_kv.
function line_kv_filter(threshold_kv::Float64)
    return line ->
        get_available(line) &&
        min(line.arc.from.base_voltage, line.arc.to.base_voltage) >= threshold_kv
end

# Branch connects to a study bus.
function line_bus_filter(buses::Set{PSY.ACBus})
    numbers = Set(PSY.get_number(b) for b in buses)
    return branch ->
        get_available(branch) &&
        any(arc -> any(in(numbers), arc), _arc_tuples(branch))
end

# MonitoredLine is above threshold_kv, or connects to a study bus.
function monitored_line_filter(threshold_kv::Float64, study_buses::Set{PSY.ACBus})
    kv_filter = line_kv_filter(threshold_kv)
    bus_filter = line_bus_filter(study_buses)
    return line -> kv_filter(line) || bus_filter(line)
end

# PNM drops a mixed-type parallel group (e.g. Line + MonitoredLine) unless every member
# passes its filter, but still maps the passing members to the dropped group's name. An
# outage monitoring one of them then hits a KeyError in PSI, so if any member passes,
# make them all pass.
function include_mixed_parallel_partners(
    filters::Dict{DataType,Function},
    ptdf::VirtualPTDF,
)
    partners = Dict{DataType,Set{String}}(T => Set{String}() for T in keys(filters))
    parallel_groups = PNM.get_parallel_branch_map(PNM.get_network_reduction_data(ptdf))
    for group in values(parallel_groups)
        group isa PNM.MixedBranchesParallel || continue
        members = [b for b in group.branches if haskey(filters, typeof(b))]
        any(b -> filters[typeof(b)](b), members) || continue
        for b in members
            push!(partners[typeof(b)], PSY.get_name(b))
        end
    end
    return Dict{DataType,Function}(
        T => (b -> base_filter(b) || PSY.get_name(b) in partners[T]) for
        (T, base_filter) in filters
    )
end

function add_n1_outages!(
    sys::PSY.System,
    threshold_kv::Float64,
    study_buses::Set{PSY.ACBus},
    monitored_line_kv::Float64,
)
    kv_filter = line_kv_filter(threshold_kv)
    bus_filter = line_bus_filter(study_buses)
    study_filter = l -> kv_filter(l) && bus_filter(l)
    monitored_kv_filter = line_kv_filter(monitored_line_kv)
    lines = collect(get_components(study_filter, Line, sys))
    monitored_lines = collect(
        get_components(l -> monitored_kv_filter(l) || study_filter(l), MonitoredLine, sys),
    )
    monitored = PSY.ACTransmission[lines; monitored_lines]
    report(
        "N-1: $(length(lines)) Line outages, each monitoring $(length(lines)) Lines and $(length(monitored_lines)) MonitoredLines",
    )
    for line in lines
        outage = FixedForcedOutage(; outage_status = 0.0, monitored_components = monitored)
        add_supplemental_attribute!(sys, line, outage)
    end
    return lines
end

function ignore_must_run!(sys::PSY.System)
    for gen in get_components(
        Union{ThermalStandard,HydroDispatch,HydroTurbine,HydroPumpTurbine},
        sys,
    )
        limits = PSY.get_active_power_limits(gen)
        PSY.set_active_power_limits!(gen, (min = 0.0, max = limits.max))
    end
    for pump in get_components(HydroPumpTurbine, sys)
        limits = PSY.get_active_power_limits_pump(pump)
        PSY.set_active_power_limits_pump!(pump, (min = 0.0, max = limits.max))
    end
    return
end

function add_load_growth_sites!(
    sys::PSY.System,
    buses::Set{PSY.ACBus};
    threshold_kv::Float64,
)
    isempty(buses) && error("No study buses given to add_load_growth_sites!")
    site_buses = filter(b -> PSY.get_base_voltage(b) >= threshold_kv, buses)
    isempty(site_buses) && error(
        "None of the $(length(buses)) study buses are at or above $(threshold_kv) kV",
    )
    loads = vcat(
        collect(get_components(l -> get_bus(l) in site_buses, PowerLoad, sys)),
        collect(get_components(l -> get_bus(l) in site_buses, StandardLoad, sys)),
    )
    any(get_available, loads) || error(
        "No available PowerLoad or StandardLoad found on the $(length(site_buses)) study buses at or above $(threshold_kv) kV. Load types present on those buses: ",
        unique(
            typeof.(get_components(l -> get_bus(l) in site_buses, PSY.ElectricLoad, sys)),
        ),
    )
    base_power = PSY.get_base_power(sys)
    #for bus in unique(get_bus(l) for l in loads if get_available(l))
    for bus in site_buses
        site = LoadGrowthSite(;
            name = "$(get_name(bus))_growth",
            available = true,
            bus = bus,
            base_power = base_power,
        )
        add_component!(sys, site)
    end
    return
end

function peak_load_time(sys::PSY.System)
    loads = collect(
        get_components(
            l -> PSY.has_time_series(l, SingleTimeSeries, "max_active_power"),
            PSY.StaticLoad,
            sys,
        ),
    )
    isempty(loads) && error(
        "No StaticLoad with a SingleTimeSeries \"max_active_power\" found. Load types present: ",
        unique(typeof.(get_components(PSY.ElectricLoad, sys))),
    )
    timestamps =
        get_time_series_timestamps(SingleTimeSeries, first(loads), "max_active_power")
    total_load =
        sum(get_time_series_values(SingleTimeSeries, d, "max_active_power") for d in loads)
    return timestamps[argmax(total_load)]
end

function _max_generation(gen::PSY.Generator, n::Int)
    PSY.has_time_series(gen, SingleTimeSeries, "max_active_power") &&
        return get_time_series_values(SingleTimeSeries, gen, "max_active_power")
    return fill(PSY.get_max_active_power(gen), n)
end

function peak_net_load_time(sys::PSY.System)
    loads = collect(
        get_components(
            l -> PSY.has_time_series(l, SingleTimeSeries, "max_active_power"),
            PSY.StaticLoad,
            sys,
        ),
    )
    isempty(loads) && error(
        "No StaticLoad with a SingleTimeSeries \"max_active_power\" found. Load types present: ",
        unique(typeof.(get_components(PSY.ElectricLoad, sys))),
    )
    timestamps =
        get_time_series_timestamps(SingleTimeSeries, first(loads), "max_active_power")
    n = length(timestamps)
    bus_net = Dict{Int,Vector{Float64}}()
    for load in loads
        net = get!(() -> zeros(n), bus_net, PSY.get_number(get_bus(load)))
        net .+= get_time_series_values(SingleTimeSeries, load, "max_active_power")
    end
    for gen in get_components(
        g -> get_available(g) && haskey(bus_net, PSY.get_number(get_bus(g))),
        PSY.Generator,
        sys,
    )
        bus_net[PSY.get_number(get_bus(gen))] .-= _max_generation(gen, n)
    end
    net_load = sum(max.(net, 0.0) for net in values(bus_net))
    return timestamps[argmax(net_load)]
end

import ArchGDAL
function _gpkg_buses(sys, gpkg_path, label)
    zone = ArchGDAL.read(gpkg_path) do dataset
        layer = ArchGDAL.getlayer(dataset, 0)
        src = ArchGDAL.importWKT(
            ArchGDAL.toWKT(ArchGDAL.getspatialref(layer));
            order = :trad,
        )
        dst = ArchGDAL.importEPSG(4326; order = :trad)
        zone = reduce(
            ArchGDAL.union,
            ArchGDAL.getgeom(f) for f in layer if ArchGDAL.getfield(f, "zone") == label
        )
        ArchGDAL.createcoordtrans(t -> ArchGDAL.transform!(zone, t), src, dst)
        zone
    end
    buses = Set{ACBus}()
    for geo in PSY.get_supplemental_attributes(PSY.GeographicInfo, sys)
        geo_json = PSY.get_geo_json(geo)
        geo_json["type"] == "Point" || continue
        lon, lat = geo_json["coordinates"]
        ArchGDAL.intersects(zone, ArchGDAL.createpoint(lon, lat)) || continue
        union!(
            buses,
            [
                bus for
                bus in PSY.get_associated_components(sys, geo; component_type = PSY.ACBus) if
                PSY.get_available(bus)
            ],
        )
    end
    return buses
end

_arc_tuples(line) = (minmax(line.arc.from.number, line.arc.to.number),)
_arc_tuples(twt::ThreeWindingTransformer) = map(
    arc -> minmax(arc.from.number, arc.to.number),
    (twt.primary_star_arc, twt.secondary_star_arc, twt.tertiary_star_arc),
)

const RATING_UPGRADE_COST_PER_KM = Dict{Float64,Float64}(
    69.0 => 0.41,
    115.0 => 0.48,
    138.0 => 0.48,
    161.0 => 0.48,
    230.0 => 0.48,
    345.0 => 0.76,
    500.0 => 1.05,
    765.0 => 1.46,
)

const SUSCEPTANCE_UPGRADE_COST_PER_KM = Dict{Float64,Float64}(
    69.0 => 1.6,
    115.0 => 1.8,
    138.0 => 1.9,
    161.0 => 1.9,
    230.0 => 2.0,
    345.0 => 3.2,
    500.0 => 4.1,
    765.0 => 5.25,
)

_line_kv(line::UpgradeableLine) = min(line.arc.from.base_voltage, line.arc.to.base_voltage)

function _cost_per_km(table::Dict{Float64,Float64}, kv::Float64)
    nearest = argmin(k -> abs(k - kv), keys(table))
    return table[nearest]
end

function add_branch_upgrades!(
    sys::PSY.System;
    study_buses::Set{PSY.ACBus},
)
    arc_counts = Dict{Tuple{Int,Int},Int}()
    for b in get_components(ACTransmission, sys)
        for arc in _arc_tuples(b)
            arc_counts[arc] = get(arc_counts, arc, 0) + 1
        end
    end
    for T in UPGRADEABLE_LINE_TYPES,
        line in get_components(line_bus_filter(study_buses), T, sys)

        arc_counts[only(_arc_tuples(line))] == 1 || continue
        km = get(PSY.get_ext(line), "route_length_km", nothing)
        if km === nothing
            @warn "Skipping upgrade candidate $(PSY.get_name(line)): no \"route_length_km\" in ext."
            continue
        end
        kv = _line_kv(line)
        rating = PSY.get_rating(line)
        set_branch_upgrade!(line, BranchUpgrade(;
            rating_addition = 0.65 * rating,
            emergency_rating_addition = 0.65 * rating,
            cost = km * _cost_per_km(RATING_UPGRADE_COST_PER_KM, kv),
            susceptance_addition = 1.0 * PSY.get_series_susceptance(line),
            susceptance_rating_addition = 1.0 * rating,
            susceptance_emergency_rating_addition = 1.0 * rating,
            susceptance_cost = km * _cost_per_km(SUSCEPTANCE_UPGRADE_COST_PER_KM, kv),
        ))
    end
    return
end

function build_template(
    sys::PSY.System;
    study_buses::Set{PSY.ACBus},
    monitored_line_kv::Float64,
)
    ptdf = VirtualPTDF(sys)
    base_filters = Dict{DataType,Function}(
        Line => line_bus_filter(study_buses),
        MonitoredLine => monitored_line_filter(monitored_line_kv, study_buses),
    )
    for T in TRANSFORMER_TYPES
        base_filters[T] = line_bus_filter(study_buses)
    end
    filters = include_mixed_parallel_partners(base_filters, ptdf)
    template = ProblemTemplate(NetworkModel(AreaPTDFPowerModel; PTDF_matrix = ptdf))
    set_device_model!(template, DeviceModel(ThermalStandard, ThermalBasicDispatch))
    set_device_model!(template, DeviceModel(ThermalMultiStart, ThermalBasicDispatch))
    set_device_model!(template, DeviceModel(RenewableNonDispatch, FixedOutput))
    set_device_model!(template, DeviceModel(RenewableDispatch, FixedOutput))
    set_device_model!(template, DeviceModel(HydroDispatch, HydroDispatchRunOfRiver))
    set_device_model!(template, DeviceModel(HydroTurbine, HydroTurbineEnergyDispatch))
    set_device_model!(template, DeviceModel(HydroReservoir, HydroEnergyModelReservoir))
    set_device_model!(
        template,
        DeviceModel(
            HydroPumpTurbine,
            HydroPumpEnergyDispatch;
            attributes = Dict("reservation" => false),
        ),
    )
    set_device_model!(
        template,
        DeviceModel(
            EnergyReservoirStorage,
            StorageDispatchWithReserves;
            attributes = Dict(
                "reservation" => false,
                "cycling_limits" => false,
                "energy_target" => false,
                "complete_coverage" => false,
                "regularization" => false,
            ),
        ),
    )
    set_device_model!(template, DeviceModel(PowerLoad, StaticPowerLoad))
    set_device_model!(template, DeviceModel(StandardLoad, StaticPowerLoad))
    set_device_model!(template, DeviceModel(LoadGrowthSite, PowerLoadGrowth))
    set_device_model!(template, DeviceModel(InterruptiblePowerLoad, PowerLoadDispatch))
    set_device_model!(template, DeviceModel(AreaInterchange, StaticBranch))
    set_device_model!(
        template,
        DeviceModel(TwoTerminalGenericHVDCLine, HVDCTwoTerminalLossless),
    )
    set_device_model!(template, DeviceModel(TwoTerminalVSCLine, HVDCTwoTerminalLossless))
    set_device_model!(template, DeviceModel(TwoTerminalLCCLine, HVDCTwoTerminalLossless))
    set_device_model!(
        template,
        DeviceModel(SynchronousCondenser, SynchronousCondenserBasicDispatch),
    )
    set_service_model!(
        template,
        ServiceModel(TransmissionInterface, ConstantMaxInterfaceFlow),
    )
    set_device_model!(
        template,
        DeviceModel(
            Line,
            StaticBranchUpgrade;
            attributes = Dict{String,Any}(
                "filter_function" => filters[Line],
            ),
        ),
    )
    set_device_model!(
        template,
        DeviceModel(
            MonitoredLine,
            StaticBranchUpgrade;
            attributes = Dict{String,Any}(
                "filter_function" => filters[MonitoredLine],
            ),
        ),
    )
    set_service_model!(template, ServiceModel(VariableReserve{ReserveUp}, RangeReserve))
    set_service_model!(template, ServiceModel(VariableReserve{ReserveDown}, RangeReserve))
    set_service_model!(template, ServiceModel(ConstantReserve{ReserveUp}, RangeReserve))
    set_service_model!(template, ServiceModel(ConstantReserve{ReserveDown}, RangeReserve))
    for T in TRANSFORMER_TYPES
        isempty(get_components(filters[T], T, sys)) && continue
        set_device_model!(
            template,
            DeviceModel(
                T,
                StaticBranch;
                use_slacks = true,
                attributes = Dict{String,Any}("filter_function" => filters[T]),
            ),
        )
    end
    return template
end

################################################################################
# Problems

function fix_slacks!(model::DecisionModel, slack_values::Dict{Tuple{Any,Any},Float64})
    variables = PSI.get_variables(PSI.get_optimization_container(model))
    for ((key, index), value) in slack_values
        JuMP.fix(variables[key][index...], value; force = true)
    end
    return
end

function presolve_slacks!(model::DecisionModel, sys::PSY.System)
    container = PSI.get_optimization_container(model)
    jump_model = PSI.get_jump_model(container)
    t = first(PSI.get_time_steps(container))
    slacks = Dict{Tuple{Any,Any},JuMP.VariableRef}()
    for (key, variables) in PSI.get_variables(container)
        occursin("Slack", string(nameof(PSI.get_entry_type(key)))) || continue
        indices = if variables isa JuMP.Containers.SparseAxisArray
            eachindex(variables)
        else
            Iterators.product(axes(variables)...)
        end
        for index in indices
            slacks[(key, index)] = variables[index...]
        end
    end
    if isempty(slacks)
        report("Slack presolve: no slack variables in the model")
        return Dict{Tuple{Any,Any},Float64}()
    end

    load = PSI.get_variable(container, ActivePowerVariable(), LoadGrowthSite)
    held = JuMP.VariableRef[load[name, t] for name in axes(load, 1)]
    for d in values(get_upgrade_decisions(container, sys, t))
        push!(held, d.rating, d.susceptance)
    end
    for variable in held
        JuMP.fix(variable, 0.0; force = true)
    end

    JuMP.@objective(jump_model, Min, sum(unique(values(slacks))))
    JuMP.optimize!(jump_model)
    if !JuMP.is_solved_and_feasible(jump_model)
        message = "Slack presolve failed: $(JuMP.termination_status(jump_model))"
        report(message)
        error(message)
    end

    slack_values = Dict{Tuple{Any,Any},Float64}(
        id => max(0.0, JuMP.value(slack)) for (id, slack) in slacks
    )
    total = JuMP.objective_value(jump_model)
    fix_slacks!(model, slack_values)
    for variable in held
        JuMP.unfix(variable)
        JuMP.set_lower_bound(variable, 0.0)
    end

    base_power = PSY.get_base_power(sys)
    nonzero = sort!([id => v for (id, v) in slack_values if v > 1e-6]; by = last, rev = true)
    report(
        "Slack presolve: added $(total) p.u. ($(total * base_power) MW) in total; $(length(nonzero)) of $(length(slack_values)) slacks nonzero",
    )
    for ((key, index), value) in nonzero
        meta = isempty(key.meta) ? "" : " $(key.meta)"
        report(
            "  $(nameof(PSI.get_component_type(key)))$(meta) $(join(index, ", ")) [$(nameof(PSI.get_entry_type(key)))]: $(value) p.u. ($(value * base_power) MW)",
        )
    end
    return slack_values
end

function solve_cost_curve(
    sys::PSY.System,
    template::ProblemTemplate,
    demand_targets::Vector{Float64};
    initial_time::DateTime,
    optimizer = JuMP.optimizer_with_attributes(
        Xpress.Optimizer,
        "RANDOMSEED" => 0,
        "logfile" => SOLVER_LOG,
    ),
)
    load_names = PSY.get_name.(get_available_components(LoadGrowthSite, sys))
    load_lb = Dict{String,Float64}(name => 0.0 for name in load_names)
    rating_lb = Dict{Tuple{DataType,String},Float64}()
    susceptance_lb = Dict{Tuple{DataType,String},Float64}()

    targets = sort(demand_targets)
    results = fill(NaN, length(targets), 2)
    slack_values = nothing
    for (i, target) in enumerate(targets)
        model = DecisionModel(
            template,
            sys;
            horizon = Hour(1),
            initial_time = initial_time,
            optimizer = optimizer,
            optimizer_solve_log_print = true,
        )
        build!(model; output_dir = mktempdir(; cleanup = true)) ==
        PSI.ModelBuildStatus.BUILT || error("Build failed for target $(target)")
        if slack_values === nothing
            slack_values = presolve_slacks!(model, sys)
        else
            fix_slacks!(model, slack_values)
        end

        container = PSI.get_optimization_container(model)
        jump_model = PSI.get_jump_model(container)
        t = first(PSI.get_time_steps(container))

        load = PSI.get_variable(container, ActivePowerVariable(), LoadGrowthSite)
        decisions = get_upgrade_decisions(container, sys, t)
        for name in load_names
            JuMP.set_lower_bound(load[name, t], load_lb[name])
        end
        for (key, d) in decisions
            JuMP.set_lower_bound(d.rating, get(rating_lb, key, 0.0))
            JuMP.set_lower_bound(d.susceptance, get(susceptance_lb, key, 0.0))
        end

        added_demand = sum(load[name, t] for name in load_names)
        JuMP.@constraint(jump_model, added_demand == target)
        # TODO: operational costs?
        JuMP.@objective(
            jump_model,
            Min,
            sum(
                d.upgrade.cost * d.rating + d.upgrade.susceptance_cost * d.susceptance
                for d in values(decisions)
            )
        )

        if !(solve!(model) == PSI.RunStatus.SUCCESSFULLY_FINALIZED)
            @error("Solve failed for target $(target)")
            report("Solve failed for target $(target)")
            break
        end

        for name in load_names
            load_lb[name] = max(0.0, JuMP.value(load[name, t]))
        end
        for (key, d) in decisions
            rating_lb[key] = round(JuMP.value(d.rating))
            susceptance_lb[key] = round(JuMP.value(d.susceptance))
        end

        results[i, 1] = JuMP.value(added_demand)
        results[i, 2] = JuMP.objective_value(jump_model)
        report(
            "Added demand: $(JuMP.value(added_demand)); cost: $(JuMP.objective_value(jump_model))",
        )
    end
    return results
end

function solve_headroom(
    sys::PSY.System,
    template::ProblemTemplate;
    initial_time::DateTime,
    study_buses::Set{PSY.ACBus},
    optimizer = JuMP.optimizer_with_attributes(
        Xpress.Optimizer,
        "RANDOMSEED" => 0,
        "logfile" => SOLVER_LOG,
    ),
)
    load_names = PSY.get_name.(get_available_components(LoadGrowthSite, sys))
    model = DecisionModel(
        template,
        sys;
        horizon = Hour(1),
        initial_time = initial_time,
        optimizer = optimizer,
        optimizer_solve_log_print = true,
    )
    build!(model; output_dir = mktempdir(; cleanup = true)) == PSI.ModelBuildStatus.BUILT ||
        error("Build failed for headroom model")
    presolve_slacks!(model, sys)

    container = PSI.get_optimization_container(model)
    jump_model = PSI.get_jump_model(container)
    t = first(PSI.get_time_steps(container))

    load = PSI.get_variable(container, ActivePowerVariable(), LoadGrowthSite)
    for d in values(get_upgrade_decisions(container, sys, t))
        JuMP.fix(d.rating, 0.0; force = true)
        JuMP.fix(d.susceptance, 0.0; force = true)
    end

    added_demand = sum(load[name, t] for name in load_names)
    JuMP.@objective(jump_model, Max, added_demand)

    solve!(model) == PSI.RunStatus.SUCCESSFULLY_FINALIZED ||
        error("Solve failed for headroom model")

    loads = Dict{String,Float64}(name => JuMP.value(load[name, t]) for name in load_names)
    headroom = JuMP.value(added_demand)
    base_power = PSY.get_base_power(sys)
    report("System base: $(base_power) MVA; power values below are in system per-unit")
    report("System headroom: $(headroom)")
    balance = report_solution(model, study_buses)
    return (
        headroom = headroom,
        loads = loads,
        balance = balance,
        base_power = base_power,
    )
end

################################################################################
# Test cases, combining data preparation with problem invocation

function prepare_study!(
    sys::PSY.System;
    outage_threshold_kv::Float64 = 0.0,
    monitored_line_kv::Float64 = 100.0,
    study_buses::Set{PSY.ACBus} = Set(get_available_components(ACBus, sys)),
    initial_time::DateTime = PSI.UNSET_INI_TIME,
)
    report(
        "Preparing study: initial_time = $(initial_time), $(length(study_buses)) study buses",
    )
    set_units_base_system!(sys, UnitSystem.SYSTEM_BASE)
    ignore_must_run!(sys)
    add_n1_outages!(sys, outage_threshold_kv, study_buses, monitored_line_kv)
    add_load_growth_sites!(
        sys,
        study_buses;
        threshold_kv = outage_threshold_kv,
    )
    add_branch_upgrades!(
        sys;
        study_buses = study_buses,
    )
    template = build_template(
        sys;
        study_buses = study_buses,
        monitored_line_kv = monitored_line_kv,
    )
    report("Load growth sites: $(length(get_available_components(LoadGrowthSite, sys)))")
    for T in UPGRADEABLE_LINE_TYPES
        devices = PSI.get_available_components(PSI.get_model(template, T), sys)
        report(
            "$(nameof(T)): $(length(devices)) modeled, $(count(has_branch_upgrade, devices)) with branch upgrades",
        )
    end
    for T in TRANSFORMER_TYPES
        device_model = PSI.get_model(template, T)
        device_model === nothing && continue
        devices = PSI.get_available_components(device_model, sys)
        report("$(nameof(T)): $(length(devices)) modeled")
    end
    return template
end

function preset_cost_curve(
    sys::PSY.System;
    demand_targets::Vector{Float64} = [0.0],
    initial_time::DateTime = PSI.UNSET_INI_TIME,
    kwargs...,
)
    template = prepare_study!(sys; initial_time = initial_time, kwargs...)
    return solve_cost_curve(
        sys,
        template,
        demand_targets;
        initial_time = initial_time,
    )
end

function preset_headroom(
    sys::PSY.System;
    initial_time::DateTime = PSI.UNSET_INI_TIME,
    study_buses::Set{PSY.ACBus} = Set(get_available_components(ACBus, sys)),
    kwargs...,
)
    template = prepare_study!(
        sys;
        initial_time = initial_time,
        study_buses = study_buses,
        kwargs...,
    )
    return solve_headroom(
        sys,
        template;
        initial_time = initial_time,
        study_buses = study_buses,
    )
end

function _build_5bus()
    sys = build_system(PSITestSystems, "c_sys5")
    for line in get_components(Line, sys)
        PSY.get_ext(line)["route_length_km"] = 1.0
    end
    return sys
end

function _build_RTS()
    sys = build_system(PSISystems, "RTS_GMLC_DA_sys")
    path = joinpath(
        PowerSystemCaseBuilder.RTS_DIR,
        "RTS_Data",
        "SourceData",
        "branch.csv",
    )
    rows = split.(readlines(path), ',')
    uid = findfirst(==("UID"), rows[1])
    len = findfirst(==("Length"), rows[1])
    for row in rows[2:end]
        line = get_component(Line, sys, row[uid])
        km = parse(Float64, row[len])
        (line === nothing || km == 0.0) && continue
        PSY.get_ext(line)["route_length_km"] = km
    end
    transform_single_time_series!(sys, Hour(1), Hour(1))
    return sys
end

function preset_cost_curve_5bus(demand_targets::Vector{Float64} = [0.0])
    sys = _build_5bus()
    return preset_cost_curve(sys; demand_targets = demand_targets, outage_threshold_kv = 0.0)
end

function preset_cost_curve_RTS(
    demand_targets::Vector{Float64} = [0.0],
    time_function::Function = peak_load_time,
)
    sys = _build_RTS()
    return preset_cost_curve(
        sys;
        demand_targets = demand_targets,
        outage_threshold_kv = 0.0,
        initial_time = time_function(sys),
    )
end

function preset_cost_curve_EI(
    psy_path::String,
    gpkg_path::String,
    state_code::String,
    demand_targets::Vector{Float64} = collect(70.0:10.0:100.0),
    time_function::Function = peak_net_load_time,
)
    sys = PSY.System(psy_path)
    transform_single_time_series!(sys, Hour(1), Hour(1))
    return preset_cost_curve(
        sys;
        demand_targets = demand_targets,
        outage_threshold_kv = 345.0,
        initial_time = time_function(sys),
        study_buses = _gpkg_buses(sys, gpkg_path, state_code),
    )
end

function preset_headroom_5bus()
    sys = _build_5bus()
    return preset_headroom(sys; outage_threshold_kv = 0.0)
end

function preset_headroom_RTS(time_function::Function = peak_load_time)
    sys = _build_RTS()
    return preset_headroom(sys; outage_threshold_kv = 0.0, initial_time = time_function(sys))
end

function preset_RTS(demand_targets::Vector{Float64} = [0.0])
    headroom_peak = preset_headroom_RTS(peak_load_time)
    cost_curve_peak = preset_cost_curve_RTS(demand_targets, peak_load_time)
    headroom_peak_net = preset_headroom_RTS(peak_net_load_time)
    cost_curve_peak_net = preset_cost_curve_RTS(demand_targets, peak_net_load_time)
    return (
        peak = (headroom = headroom_peak, cost_curve = cost_curve_peak),
        peak_net = (headroom = headroom_peak_net, cost_curve = cost_curve_peak_net),
    )
end

function preset_headroom_EI(psy_path::String, gpkg_path::String, state_code::String, time_function::Function = peak_net_load_time)
    sys = PSY.System(psy_path)
    transform_single_time_series!(sys, Hour(1), Hour(1))
    return preset_headroom(
        sys;
        outage_threshold_kv = 345.0,
        initial_time = time_function(sys),
        study_buses = _gpkg_buses(sys, gpkg_path, state_code),
    )
end
