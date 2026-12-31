import PowerSimulations as PSI
import PowerSystems as PSY
import PowerNetworkMatrices as PNM
import HydroPowerSimulations as HPS

const REPORT_ZERO_TOLERANCE = 1e-6
const REPORT_LIMIT_FRACTION = 0.999
const REPORT_NEAR_LIMIT_FRACTION = 0.9

const _REPORT_LINE_TYPES = (PSY.Line, PSY.MonitoredLine)
const _REPORT_HVDC_TYPES =
    (PSY.TwoTerminalGenericHVDCLine, PSY.TwoTerminalVSCLine, PSY.TwoTerminalLCCLine)

struct ReportItem
    name::String
    value::Float64
    detail::String
end

struct DeviceInjection
    group::Symbol
    type::DataType
    name::String
    in_region::Bool
    value::Float64
    detail::String
end

struct FlowRecord
    name::String
    flow::Float64
    limits::NamedTuple{(:min, :max), Tuple{Float64, Float64}}
    worst_loading::Float64
    detail::String
end

_fmt(x::Real) = string(round(x; digits = 4))
_percent(x::Real) = string(round(100.0 * x; digits = 1), "%")
_is_zero(x::Real) = abs(x) <= REPORT_ZERO_TOLERANCE
_direction(x::Real) = "$(x >= 0.0 ? "export" : "import") $(_fmt(abs(x)))"

function _solved_array(model::PSI.DecisionModel, field::Symbol, key)
    results = getfield(PSI.get_store(model), field)
    haskey(results, key) || return nothing
    return first(values(results[key]))
end

function _solved_values(model::PSI.DecisionModel, field::Symbol, key)
    array = _solved_array(model, field, key)
    array === nothing && return nothing
    isempty(array.data) && return Dict{String, Float64}()
    return Dict{String, Float64}(zip(axes(array, 1), array.data[:, 1]))
end

_solved_variable(model, T, U, meta = "") =
    _solved_values(model, :variables, PSI.VariableKey(T, U, meta))
_solved_parameter(model, T, U, meta = "") =
    _solved_values(model, :parameters, PSI.ParameterKey(T, U, meta))
_solved_expression(model, T, U, meta = "") =
    _solved_values(model, :expressions, PSI.ExpressionKey(T, U, meta))

_branch_arcs(branch::PSY.ACTransmission) = (PSY.get_arc(branch),)
_branch_arcs(twt::PSY.ThreeWindingTransformer) = (
    PSY.get_primary_star_arc(twt),
    PSY.get_secondary_star_arc(twt),
    PSY.get_tertiary_star_arc(twt),
)

function _report_context(model::PSI.DecisionModel, study_buses::Set{PSY.ACBus})
    sys = PSI.get_system(model)
    network_model = PSI.get_network_model(PSI.get_template(model))
    reduction = PSI.get_network_reduction(network_model)
    numbers = Set{Int}(PNM.get_mapped_bus_number(reduction, b) for b in study_buses)
    bus_areas = Dict{Int, String}()
    for bus in PSY.get_components(PSY.ACBus, sys)
        area = PSY.get_area(bus)
        area === nothing && continue
        bus_areas[PSY.get_number(bus)] = PSY.get_name(area)
    end
    for twt in PSY.get_components(PSY.ThreeWindingTransformer, sys)
        primary = PSY.get_from(PSY.get_primary_star_arc(twt))
        star = PNM.get_mapped_bus_number(reduction, PSY.get_star_bus(twt))
        PNM.get_mapped_bus_number(reduction, primary) in numbers && push!(numbers, star)
        area = PSY.get_area(primary)
        area === nothing || (bus_areas[star] = PSY.get_name(area))
    end
    injections = _solved_array(
        model,
        :expressions,
        PSI.ExpressionKey(PSI.ActivePowerBalance, PSY.ACBus),
    ).data[:, 1]
    return (
        model = model,
        sys = sys,
        template = PSI.get_template(model),
        ptdf = PSI.get_PTDF_matrix(network_model),
        reduction = reduction,
        numbers = numbers,
        areas = Set{String}(
            PSY.get_name(PSY.get_area(b)) for
            b in study_buses if PSY.get_area(b) !== nothing
        ),
        bus_areas = bus_areas,
        injections = injections,
    )
end

_in_region(bus::PSY.ACBus, ctx) =
    PNM.get_mapped_bus_number(ctx.reduction, bus) in ctx.numbers

_arc_flow(arc::Tuple{Int, Int}, ctx) = sum(ctx.ptdf[arc, :] .* ctx.injections)

function _export_sign(from_in::Bool, to_in::Bool)
    from_in == to_in && return 0
    return from_in ? 1 : -1
end

_device_sign(interchange::PSY.AreaInterchange, ctx) = _export_sign(
    PSY.get_name(PSY.get_from_area(interchange)) in ctx.areas,
    PSY.get_name(PSY.get_to_area(interchange)) in ctx.areas,
)
_device_sign(::PSY.ThreeWindingTransformer, ctx) = 0
function _device_sign(branch::PSY.Branch, ctx)
    arc = PSY.get_arc(branch)
    return _export_sign(
        _in_region(PSY.get_from(arc), ctx),
        _in_region(PSY.get_to(arc), ctx),
    )
end

function _interface_sign(interface::PSY.TransmissionInterface, ctx)
    directions = PSY.get_direction_mapping(interface)
    orientations = Set{Int}()
    for device in PSY.get_contributing_devices(ctx.sys, interface)
        sign = _device_sign(device, ctx)
        sign == 0 && continue
        push!(orientations, sign * get(directions, PSY.get_name(device), 1))
    end
    length(orientations) == 1 && return only(orientations)
    return 0
end

function _device_injections(ctx)
    records = DeviceInjection[]
    for device_model in values(PSI.get_device_models(ctx.template))
        T = PSI.get_component_type(device_model)
        T <: Union{PSY.Generator, PSY.ElectricLoad, PSY.Storage} || continue
        _add_injections!(records, T, PSI.get_available_components(device_model, ctx.sys), ctx)
    end
    return records
end

function _add_injections!(records, ::Type{T}, devices, ctx) where {T <: PSY.Generator}
    dispatch = _solved_variable(ctx.model, PSI.ActivePowerVariable, T)
    fixed = _solved_parameter(ctx.model, PSI.ActivePowerTimeSeriesParameter, T)
    pump = _solved_variable(ctx.model, HPS.ActivePowerPumpVariable, T)
    for device in devices
        name = PSY.get_name(device)
        in_region = _in_region(PSY.get_bus(device), ctx)
        if dispatch === nothing
            push!(
                records,
                DeviceInjection(:generation, T, name, in_region, fixed[name], " (fixed)"),
            )
        else
            detail = " / $(_fmt(PSY.get_max_active_power(device)))"
            push!(
                records,
                DeviceInjection(:generation, T, name, in_region, dispatch[name], detail),
            )
        end
        pump === nothing || push!(
            records,
            DeviceInjection(:storage, T, name, in_region, -pump[name], " (pumping)"),
        )
    end
    return
end

function _add_injections!(records, ::Type{T}, devices, ctx) where {T <: PSY.ElectricLoad}
    group = T === LoadGrowthSite ? :load_growth : :existing_load
    dispatch = _solved_variable(ctx.model, PSI.ActivePowerVariable, T)
    fixed = _solved_parameter(ctx.model, PSI.ActivePowerTimeSeriesParameter, T)
    for device in devices
        name = PSY.get_name(device)
        value = if dispatch !== nothing
            -dispatch[name]
        elseif fixed !== nothing && haskey(fixed, name)
            fixed[name]
        else
            -PSY.get_max_active_power(device)
        end
        push!(
            records,
            DeviceInjection(group, T, name, _in_region(PSY.get_bus(device), ctx), value, ""),
        )
    end
    return
end

function _add_injections!(records, ::Type{T}, devices, ctx) where {T <: PSY.Storage}
    charge = _solved_variable(ctx.model, PSI.ActivePowerInVariable, T)
    discharge = _solved_variable(ctx.model, PSI.ActivePowerOutVariable, T)
    for device in devices
        name = PSY.get_name(device)
        detail = " (charge $(_fmt(charge[name])), discharge $(_fmt(discharge[name])))"
        push!(
            records,
            DeviceInjection(
                :storage,
                T,
                name,
                _in_region(PSY.get_bus(device), ctx),
                discharge[name] - charge[name],
                detail,
            ),
        )
    end
    return
end

function _ac_ties(ctx)
    crossing = Dict{Tuple{Int, Int}, Float64}()
    for arc in PNM.get_arc_axis(ctx.ptdf)
        sign = _export_sign(arc[1] in ctx.numbers, arc[2] in ctx.numbers)
        sign == 0 && continue
        crossing[arc] = sign * _arc_flow(arc, ctx)
    end
    names = Dict{Tuple{Int, Int}, Vector{String}}(minmax(a...) => String[] for a in keys(crossing))
    for branch in PSY.get_components(PSY.get_available, PSY.ACTransmission, ctx.sys)
        for arc in _branch_arcs(branch)
            key = minmax(
                PNM.get_mapped_bus_number(ctx.reduction, PSY.get_from(arc)),
                PNM.get_mapped_bus_number(ctx.reduction, PSY.get_to(arc)),
            )
            haskey(names, key) || continue
            push!(names[key], "$(nameof(typeof(branch))) $(PSY.get_name(branch))")
        end
    end
    return [
        ReportItem(join([names[minmax(arc...)]; "bus $(arc[1]) - bus $(arc[2])"], ", "), value, "")
        for (arc, value) in crossing
    ]
end

function _hvdc_ties(ctx)
    items = ReportItem[]
    for T in _REPORT_HVDC_TYPES
        flows = _solved_variable(ctx.model, PSI.FlowActivePowerVariable, T)
        flows === nothing && continue
        for (name, flow) in flows
            sign = _device_sign(PSY.get_component(T, ctx.sys, name), ctx)
            sign == 0 && continue
            push!(items, ReportItem("$(nameof(T)) $(name)", sign * flow, ""))
        end
    end
    return items
end

function _loading(flow::Float64, limits)
    limit = flow >= 0.0 ? limits.max : -limits.min
    limit > 0.0 && return abs(flow) / limit
    return _is_zero(flow) ? 0.0 : Inf
end

function _limit_text(flow::Float64, limits)
    limit = flow >= 0.0 ? limits.max : -limits.min
    return "$(_fmt(flow)) / $(_fmt(limit)) ($(_percent(_loading(flow, limits))))"
end

function _worst_outages(ctx)
    worst = Dict{Tuple{DataType, String}, NamedTuple}()
    branch_maps = PNM.get_all_branch_maps_by_type(ctx.reduction)
    for V in _REPORT_LINE_TYPES
        flows = _solved_expression(ctx.model, PSI.PostContingencyBranchFlow, V)
        flows === nothing && continue
        for (uuid, entries) in
            PSI._resolve_monitored_arcs(PSI.get_model(ctx.template, V), ctx.reduction)
            for (T, name, arc, kind) in entries
                flow = flows["$(uuid)$(PSI.PSI_NAME_DELIMITER)$(name)"]
                rating = PNM.get_equivalent_emergency_rating(branch_maps[kind][T][arc])
                limits = (min = -rating, max = rating)
                loading = _loading(flow, limits)
                haskey(worst, (T, name)) && worst[(T, name)].loading >= loading && continue
                worst[(T, name)] =
                    (loading = loading, flow = flow, limits = limits, outage = uuid)
            end
        end
    end
    return worst
end

function _outage_name(uuid::Base.UUID, ctx)
    outage = PSY.get_supplemental_attribute(ctx.sys, uuid)
    return join(PSY.get_name.(PSY.get_associated_components(ctx.sys, outage)), " + ")
end

function _line_flows(::Type{T}, worst, ctx) where {T}
    records = FlowRecord[]
    flows = _solved_expression(ctx.model, PSI.PTDFBranchFlow, T)
    (flows === nothing || isempty(flows)) && return records
    branch_maps = PNM.get_all_branch_maps_by_type(ctx.reduction)
    name_to_arc = PNM.get_name_to_arc_map(ctx.reduction, T)
    line_model = PSI.get_model(ctx.template, T)
    for (name, flow) in flows
        arc, kind = name_to_arc[name]
        limits = PSI.min_max_flow_limits(branch_maps[kind][T][arc], line_model)
        loading = _loading(flow, limits)
        detail = ""
        if haskey(worst, (T, name))
            post = worst[(T, name)]
            loading = max(loading, post.loading)
            detail = ", worst outage $(_outage_name(post.outage, ctx)): $(_limit_text(post.flow, post.limits))"
        end
        push!(
            records,
            FlowRecord(name, flow, (min = limits.min, max = limits.max), loading, detail),
        )
    end
    return records
end

function _hvdc_flows(::Type{T}, ctx) where {T}
    records = FlowRecord[]
    flows = _solved_variable(ctx.model, PSI.FlowActivePowerVariable, T)
    flows === nothing && return records
    for (name, flow) in flows
        min_flow, max_flow = PSI._get_flow_bounds(PSY.get_component(T, ctx.sys, name))
        limits = (min = min_flow, max = max_flow)
        push!(records, FlowRecord(name, flow, limits, _loading(flow, limits), ""))
    end
    return records
end

function _area_interchange_flows(ctx)
    interchanges =
        collect(PSY.get_components(PSY.get_available, PSY.AreaInterchange, ctx.sys))
    area_pair(d) = (PSY.get_name(PSY.get_from_area(d)), PSY.get_name(PSY.get_to_area(d)))
    totals = Dict{Tuple{String, String}, Float64}(area_pair(d) => 0.0 for d in interchanges)
    function add_flow!(from::Int, to::Int, flow::Function)
        haskey(ctx.bus_areas, from) && haskey(ctx.bus_areas, to) || return
        a, b = ctx.bus_areas[from], ctx.bus_areas[to]
        a == b && return
        haskey(totals, (a, b)) || haskey(totals, (b, a)) || return
        value = flow()
        haskey(totals, (a, b)) && (totals[(a, b)] += value)
        haskey(totals, (b, a)) && (totals[(b, a)] -= value)
        return
    end
    if !isempty(interchanges)
        for arc in PNM.get_arc_axis(ctx.ptdf)
            add_flow!(arc[1], arc[2], () -> _arc_flow(arc, ctx))
        end
        for T in _REPORT_HVDC_TYPES
            flows = _solved_variable(ctx.model, PSI.FlowActivePowerVariable, T)
            flows === nothing && continue
            for (name, flow) in flows
                arc = PSY.get_arc(PSY.get_component(T, ctx.sys, name))
                add_flow!(
                    PSY.get_number(PSY.get_from(arc)),
                    PSY.get_number(PSY.get_to(arc)),
                    () -> flow,
                )
            end
        end
    end
    scheduled = _solved_variable(ctx.model, PSI.FlowActivePowerVariable, PSY.AreaInterchange)
    return map(interchanges) do d
        name = PSY.get_name(d)
        flow = totals[area_pair(d)]
        flow_limits = PSY.get_flow_limits(d)
        limits = (min = -flow_limits.to_from, max = flow_limits.from_to)
        sign = _device_sign(d, ctx)
        detail = sign == 0 ? "" : ", $(_direction(sign * flow))"
        if scheduled !== nothing && haskey(scheduled, name)
            detail *= ", model variable $(_limit_text(scheduled[name], limits)), gap $(_fmt(flow - scheduled[name]))"
        end
        FlowRecord(name, flow, limits, _loading(flow, limits), detail)
    end
end

function _interface_flows(ctx)
    records = FlowRecord[]
    flows = _solved_expression(ctx.model, PSI.InterfaceTotalFlow, PSY.TransmissionInterface)
    flows === nothing && return records
    for (name, flow) in flows
        interface = PSY.get_component(PSY.TransmissionInterface, ctx.sys, name)
        flow_limits = PSY.get_active_power_flow_limits(interface)
        limits = (min = flow_limits.min, max = flow_limits.max)
        sign = _interface_sign(interface, ctx)
        detail = sign == 0 ? "" : ", $(_direction(sign * flow))"
        push!(records, FlowRecord(name, flow, limits, _loading(flow, limits), detail))
    end
    return records
end

function _report_items(items::Vector{ReportItem}, indent::String; format = _fmt)
    nonzero = filter(i -> !_is_zero(i.value), items)
    for item in sort(nonzero; by = i -> (-abs(i.value), i.name))
        report("$(indent)$(item.name): $(format(item.value))$(item.detail)")
    end
    zero_count = length(items) - length(nonzero)
    zero_count > 0 && report("$(indent)$(zero_count) at zero")
    return
end

function _report_by_type(
    title::String,
    records::Vector{DeviceInjection},
    indent::String;
    sign::Float64 = 1.0,
    itemize::Bool = true,
)
    isempty(records) && return
    report("$(indent)$(title) ($(length(records))): $(_fmt(sign * sum(r.value for r in records)))")
    for T in sort(unique(r.type for r in records); by = string)
        typed = filter(r -> r.type === T, records)
        report(
            "$(indent)  $(nameof(T)) ($(length(typed))): $(_fmt(sign * sum(r.value for r in typed)))",
        )
        itemize && _report_items(
            [ReportItem(r.name, sign * r.value, r.detail) for r in typed],
            "$(indent)    ",
        )
    end
    return
end

function _report_flows(title::String, records::Vector{FlowRecord})
    isempty(records) && return
    at_limit = count(r -> r.worst_loading >= REPORT_LIMIT_FRACTION, records)
    near_limit = count(
        r -> REPORT_NEAR_LIMIT_FRACTION <= r.worst_loading < REPORT_LIMIT_FRACTION,
        records,
    )
    report(
        "$(title) ($(length(records))): $(at_limit) at or over limit, $(near_limit) more at or above $(_percent(REPORT_NEAR_LIMIT_FRACTION))",
    )
    idle(r) = _is_zero(r.flow) && _is_zero(r.worst_loading)
    for r in sort(filter(!idle, records); by = r -> (-r.worst_loading, r.name))
        report("  $(r.name): $(_limit_text(r.flow, r.limits))$(r.detail)")
    end
    idle_count = count(idle, records)
    idle_count > 0 && report("  $(idle_count) at zero")
    return
end

function _report_balance(records::Vector{DeviceInjection}, ctx)
    region = filter(r -> r.in_region, records)
    group(name) = filter(r -> r.group === name, region)
    total(name) = sum(r.value for r in group(name); init = 0.0)
    ac_ties = _ac_ties(ctx)
    hvdc_ties = _hvdc_ties(ctx)
    ac_export = sum(i.value for i in ac_ties; init = 0.0)
    hvdc_export = sum(i.value for i in hvdc_ties; init = 0.0)
    balance = (
        generation = total(:generation),
        existing_load = -total(:existing_load),
        load_growth = -total(:load_growth),
        storage = total(:storage),
        net_import = -(ac_export + hvdc_export),
    )
    mismatch =
        balance.generation - balance.existing_load - balance.load_growth +
        balance.storage + balance.net_import
    report(
        "Study region balance: generation $(_fmt(balance.generation)), existing load $(_fmt(-balance.existing_load)), load growth $(_fmt(-balance.load_growth)), storage and pumping $(_fmt(balance.storage)), net import $(_fmt(balance.net_import)), mismatch $(_fmt(mismatch))",
    )
    _report_by_type("Generation", group(:generation), "  ")
    _report_by_type("Existing load", group(:existing_load), "  "; sign = -1.0)
    _report_by_type("Load growth", group(:load_growth), "  "; sign = -1.0)
    _report_by_type("Storage and pumping", group(:storage), "  ")
    report("  Net import: $(_fmt(balance.net_import))")
    for (title, items, value) in
        (("AC ties", ac_ties, ac_export), ("HVDC ties", hvdc_ties, hvdc_export))
        isempty(items) && continue
        report("    $(title) ($(length(items))): $(_direction(value))")
        _report_items(items, "      "; format = _direction)
    end
    return merge(balance, (mismatch = mismatch,))
end

function _report_outside(records::Vector{DeviceInjection})
    outside = filter(r -> !r.in_region, records)
    isempty(outside) && return
    report("Outside study region, totals only:")
    for (title, name, sign) in (
        ("Generation", :generation, 1.0),
        ("Existing load", :existing_load, -1.0),
        ("Load growth", :load_growth, -1.0),
        ("Storage and pumping", :storage, 1.0),
    )
        _report_by_type(
            title,
            filter(r -> r.group === name, outside),
            "  ";
            sign = sign,
            itemize = false,
        )
    end
    return
end

function _report_reserves(ctx)
    keys_ = filter(
        k -> PSI.get_entry_type(k) === PSI.ActivePowerReserveVariable,
        collect(keys(PSI.get_store(ctx.model).variables)),
    )
    if isempty(keys_)
        report("Reserves: none modeled")
        return
    end
    report("Reserves ($(length(keys_)))")
    for key in sort(keys_; by = k -> k.meta)
        T = PSI.get_component_type(key)
        service = PSY.get_component(T, ctx.sys, key.meta)
        provided = _solved_values(ctx.model, :variables, key)
        requirement =
            _solved_parameter(ctx.model, PSI.RequirementTimeSeriesParameter, T, key.meta)
        required =
            requirement === nothing ? PSY.get_requirement(service) :
            only(values(requirement))
        inside = Set(
            PSY.get_name(d) for d in PSY.get_contributing_devices(ctx.sys, service) if
            _in_region(PSY.get_bus(d), ctx)
        )
        items = [ReportItem(n, v, "") for (n, v) in provided if n in inside]
        from_region = sum(i.value for i in items; init = 0.0)
        report(
            "  $(key.meta) [$(T)]: requirement $(_fmt(required)), provided $(_fmt(sum(values(provided)))), from study region $(_fmt(from_region))",
        )
        _report_items(items, "    ")
    end
    return
end

function report_solution(model::PSI.DecisionModel, study_buses::Set{PSY.ACBus})
    ctx = _report_context(model, study_buses)
    records = _device_injections(ctx)
    balance = _report_balance(records, ctx)
    _report_outside(records)
    worst = _worst_outages(ctx)
    for T in (_REPORT_LINE_TYPES..., TRANSFORMER_TYPES...)
        _report_flows("$(nameof(T)) flows", _line_flows(T, worst, ctx))
    end
    for T in _REPORT_HVDC_TYPES
        _report_flows("$(nameof(T)) flows", _hvdc_flows(T, ctx))
    end
    _report_flows(
        "AreaInterchange flows, from ties, limits not enforced by the model",
        _area_interchange_flows(ctx),
    )
    _report_flows("TransmissionInterface flows", _interface_flows(ctx))
    _report_reserves(ctx)
    return balance
end
