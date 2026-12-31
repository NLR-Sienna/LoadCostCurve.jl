import PowerSimulations as PSI
import PowerSystems as PSY
import InfrastructureSystems as IS
import PowerNetworkMatrices as PNM
import JuMP

const UpgradeableLine = Union{PSY.Line, PSY.MonitoredLine}
const UPGRADEABLE_LINE_TYPES = (PSY.Line, PSY.MonitoredLine)

struct StaticBranchUpgrade <: PSI.AbstractSecurityConstrainedStaticBranch end

Base.@kwdef struct BranchUpgrade
    rating_addition::Float64
    emergency_rating_addition::Float64
    cost::Float64
    susceptance_addition::Float64
    susceptance_rating_addition::Float64
    susceptance_emergency_rating_addition::Float64
    susceptance_cost::Float64
end

struct BranchRatingUpgradeVariable <: PSI.VariableType end
struct BranchSusceptanceUpgradeVariable <: PSI.VariableType end
struct BranchUpgradeFlowVariable <: PSI.VariableType end
struct BranchUpgradeFlowConstraint <: PSI.ConstraintType end

const BRANCH_UPGRADE_EXT_KEY = "branch_upgrade"

has_branch_upgrade(line::UpgradeableLine) = haskey(PSY.get_ext(line), BRANCH_UPGRADE_EXT_KEY)
get_branch_upgrade(line::UpgradeableLine) =
    PSY.get_ext(line)[BRANCH_UPGRADE_EXT_KEY]::BranchUpgrade
set_branch_upgrade!(line::UpgradeableLine, upgrade::BranchUpgrade) =
    PSY.get_ext(line)[BRANCH_UPGRADE_EXT_KEY] = upgrade
remove_branch_upgrade!(line::UpgradeableLine) = delete!(PSY.get_ext(line), BRANCH_UPGRADE_EXT_KEY)

PSI.get_variable_binary(
    ::BranchRatingUpgradeVariable,
    ::Type{<:UpgradeableLine},
    ::StaticBranchUpgrade,
) = true
PSI.get_variable_binary(
    ::BranchSusceptanceUpgradeVariable,
    ::Type{<:UpgradeableLine},
    ::StaticBranchUpgrade,
) = true
PSI.get_variable_binary(
    ::BranchUpgradeFlowVariable,
    ::Type{<:UpgradeableLine},
    ::StaticBranchUpgrade,
) = false

function PSI.get_default_attributes(::Type{PSY.Line}, ::Type{StaticBranchUpgrade})
    return Dict{String, Any}(
        PSI.PARALLEL_BRANCH_MAX_RATING_KEY => "single_element_contingency",
        "include_planned_outages" => false,
    )
end

_get_branch_upgrade_candidates(
    devices::IS.FlattenIteratorWrapper{T},
) where {T <: UpgradeableLine} = T[d for d in devices if has_branch_upgrade(d)]

function get_branch_upgrades(devices)
    return Dict{String, BranchUpgrade}(
        PSY.get_name(d) => get_branch_upgrade(d) for d in devices if has_branch_upgrade(d)
    )
end

_is_branch_upgrade_entry(entry_type::DataType, name::String, upgrades::Dict) =
    haskey(upgrades, (entry_type, name))

function get_upgrade_decisions(container::PSI.OptimizationContainer, sys::PSY.System, t::Int)
    decisions = Dict{Tuple{DataType, String}, NamedTuple}()
    for T in UPGRADEABLE_LINE_TYPES
        PSI.has_container_key(container, BranchRatingUpgradeVariable, T) || continue
        z_r = PSI.get_variable(container, BranchRatingUpgradeVariable(), T)
        z_s = PSI.get_variable(container, BranchSusceptanceUpgradeVariable(), T)
        for name in axes(z_r, 1)
            decisions[(T, name)] = (
                upgrade = get_branch_upgrade(PSY.get_component(T, sys, name)),
                rating = z_r[name, t],
                susceptance = z_s[name, t],
            )
        end
    end
    return decisions
end

function _get_modeled_branch_upgrades(container::PSI.OptimizationContainer, sys::PSY.System)
    t = first(PSI.get_time_steps(container))
    return Dict{Tuple{DataType, String}, BranchUpgrade}(
        key => decision.upgrade for (key, decision) in get_upgrade_decisions(container, sys, t)
    )
end

function _check_branch_upgrade_network(
    net_reduction_data::PNM.NetworkReductionData,
    candidates::Vector{T},
) where {T <: UpgradeableLine}
    reductions = PNM.get_reductions(net_reduction_data)
    if !isempty(reductions)
        error(
            "StaticBranchUpgrade does not support network reductions; found $(reductions).",
        )
    end
    kept = T[]
    isempty(candidates) && return kept
    name_to_arc_map = PNM.get_name_to_arc_map(net_reduction_data, T)
    for d in candidates
        name = PSY.get_name(d)
        if !haskey(name_to_arc_map, name)
            @warn "Skipping upgrade candidate $(name): it has no arc in the network model."
            remove_branch_upgrade!(d)
            continue
        end
        _, reduction = name_to_arc_map[name]
        # TODO: parallel merges should be fine...
        if reduction != "direct_branch_map"
            error(
                "Upgrade candidate $(name) is part of a $(reduction) entry. \
                 StaticBranchUpgrade candidates must be single-circuit arcs.",
            )
        end
        push!(kept, d)
    end
    return kept
end

function _check_branch_upgrade_outage_ownership(
    sys::PSY.System,
    candidates::Vector{<:UpgradeableLine},
)
    candidate_uuids = Set(IS.get_uuid.(candidates))
    for outage in PSY.get_supplemental_attributes(PSY.Outage, sys)
        any(in(candidate_uuids), PSY.get_monitored_components(outage)) || continue
        for component in PSY.get_associated_components(sys, outage)
            if !(component isa UpgradeableLine)
                error(
                    "Outage $(IS.get_uuid(outage)) monitors a StaticBranchUpgrade candidate \
                     but is attached to $(summary(component)). Outages that monitor \
                     upgrade candidates must be attached only to PSY.Line or PSY.MonitoredLine \
                     components.",
                )
            end
        end
    end
    return
end

function _add_branch_upgrade_decision_variables!(
    container::PSI.OptimizationContainer,
    ::Type{T},
    ::Type{V},
    names::Vector{String},
) where {
    T <: Union{BranchRatingUpgradeVariable, BranchSusceptanceUpgradeVariable},
    V <: UpgradeableLine,
}
    time_steps = PSI.get_time_steps(container)
    jump_model = PSI.get_jump_model(container)
    variable = PSI.add_variable_container!(container, T(), V, names, time_steps)
    for name in names
        decision =
            JuMP.@variable(jump_model, base_name = "$(T)_$(V)_{$(name)}", binary = true)
        for t in time_steps
            variable[name, t] = decision
        end
    end
    return
end

function _add_branch_upgrade_flow_variables!(
    container::PSI.OptimizationContainer,
    ::Type{V},
    names::Vector{String},
) where {V <: UpgradeableLine}
    time_steps = PSI.get_time_steps(container)
    jump_model = PSI.get_jump_model(container)
    variable = PSI.add_variable_container!(
        container,
        BranchUpgradeFlowVariable(),
        V,
        names,
        time_steps,
    )
    for name in names, t in time_steps
        variable[name, t] = JuMP.@variable(
            jump_model,
            # TODO: we should have bounds here
            base_name = "BranchUpgradeFlowVariable_$(V)_{$(name), $(t)}",
        )
    end
    return
end

# TODO: what is this for?
function _add_branch_upgrade_injections!(
    container::PSI.OptimizationContainer,
    candidates::Vector{T},
    network_model::PSI.NetworkModel{<:PSI.AbstractPTDFModel},
) where {T <: UpgradeableLine}
    variable = PSI.get_variable(container, BranchUpgradeFlowVariable(), T)
    expression = PSI.get_expression(container, PSI.ActivePowerBalance(), PSY.ACBus)
    net_reduction_data = PSI.get_network_reduction(network_model)
    for d in candidates
        name = PSY.get_name(d)
        arc = PSY.get_arc(d)
        bus_from = PNM.get_mapped_bus_number(net_reduction_data, arc.from)
        bus_to = PNM.get_mapped_bus_number(net_reduction_data, arc.to)
        for t in PSI.get_time_steps(container)
            PSI._add_to_jump_expression!(expression[bus_from, t], variable[name, t], -1.0)
            PSI._add_to_jump_expression!(expression[bus_to, t], variable[name, t], 1.0)
        end
    end
    return
end

function _add_branch_upgrade_flows_to_existing_ptdf_expressions!(
    container::PSI.OptimizationContainer,
    candidates::Vector{T},
    network_model::PSI.NetworkModel{<:PSI.AbstractPTDFModel},
) where {T <: UpgradeableLine}
    expressions = PSI.get_expressions(container)
    ptdf_keys =
        [k for k in keys(expressions) if PSI.get_entry_type(k) === PSI.PTDFBranchFlow]
    isempty(ptdf_keys) && return
    time_steps = PSI.get_time_steps(container)
    ptdf = PSI.get_PTDF_matrix(network_model)
    net_reduction_data = PSI.get_network_reduction(network_model)
    bus_position = Dict{Int, Int}(b => i for (i, b) in enumerate(PNM.get_bus_axis(ptdf)))
    variable = PSI.get_variable(container, BranchUpgradeFlowVariable(), T)
    endpoints = map(candidates) do d
        arc = PSY.get_arc(d)
        bus_from = PNM.get_mapped_bus_number(net_reduction_data, arc.from)
        bus_to = PNM.get_mapped_bus_number(net_reduction_data, arc.to)
        (PSY.get_name(d), bus_position[bus_from], bus_position[bus_to])
    end
    for key in ptdf_keys
        V = PSI.get_component_type(key)
        flow_expr = expressions[key]
        name_to_arc_map = PNM.get_name_to_arc_map(net_reduction_data, V)
        for name in axes(flow_expr, 1)
            arc, _ = name_to_arc_map[name]
            ptdf_row = ptdf[arc, :]
            orientation_sign = PSI.get_ptdf_orientation_sign(net_reduction_data, V, name)
            for (candidate, ix_from, ix_to) in endpoints
                coefficient = orientation_sign * (ptdf_row[ix_to] - ptdf_row[ix_from])
                abs(coefficient) > PSI.PTDF_ZERO_TOL || continue
                for t in time_steps
                    JuMP.add_to_expression!(
                        flow_expr[name, t],
                        coefficient,
                        variable[candidate, t],
                    )
                end
            end
        end
    end
    return
end

function _add_branch_upgrade_flow_constraints!(
    container::PSI.OptimizationContainer,
    candidates::Vector{T},
    upgrades::Dict{String, BranchUpgrade},
) where {T <: UpgradeableLine}
    time_steps = PSI.get_time_steps(container)
    jump_model = PSI.get_jump_model(container)
    names = PSY.get_name.(candidates)
    con_on = PSI.add_constraints_container!(
        container,
        BranchUpgradeFlowConstraint(),
        T,
        names,
        time_steps;
        meta = "on",
    )
    con_off = PSI.add_constraints_container!(
        container,
        BranchUpgradeFlowConstraint(),
        T,
        names,
        time_steps;
        meta = "off",
    )
    flow = PSI.get_expression(container, PSI.PTDFBranchFlow(), T)
    upgrade_flow = PSI.get_variable(container, BranchUpgradeFlowVariable(), T)
    z_s = PSI.get_variable(container, BranchSusceptanceUpgradeVariable(), T)
    for d in candidates
        name = PSY.get_name(d)
        susceptance_ratio =
            upgrades[name].susceptance_addition / PSY.get_series_susceptance(d)
        for t in time_steps
            con_on[name, t] = JuMP.@constraint(
                jump_model,
                z_s[name, t] => {
                    upgrade_flow[name, t] - susceptance_ratio * flow[name, t] == 0.0,
                }
            )
            con_off[name, t] = JuMP.@constraint(
                jump_model,
                !z_s[name, t] => {upgrade_flow[name, t] == 0.0}
            )
        end
    end
    return
end

function _add_branch_upgrade_flows_to_ptdf_expressions!(
    container::PSI.OptimizationContainer,
    candidates::Vector{T},
) where {T <: UpgradeableLine}
    flow = PSI.get_expression(container, PSI.PTDFBranchFlow(), T)
    upgrade_flow = PSI.get_variable(container, BranchUpgradeFlowVariable(), T)
    for d in candidates
        name = PSY.get_name(d)
        for t in PSI.get_time_steps(container)
            JuMP.add_to_expression!(flow[name, t], upgrade_flow[name, t])
        end
    end
    return
end

function _branch_upgrade_rating(
    container::PSI.OptimizationContainer,
    ::Type{T},
    upgrade::BranchUpgrade,
    name::String,
    t::Int,
    base_rating::Float64,
) where {T <: UpgradeableLine}
    z_r = PSI.get_variable(container, BranchRatingUpgradeVariable(), T)
    z_s = PSI.get_variable(container, BranchSusceptanceUpgradeVariable(), T)
    return base_rating + upgrade.rating_addition * z_r[name, t] +
           upgrade.susceptance_rating_addition * z_s[name, t]
end

function _branch_upgrade_emergency_rating(
    container::PSI.OptimizationContainer,
    ::Type{T},
    upgrade::BranchUpgrade,
    name::String,
    t::Int,
    base_rating::Float64,
) where {T <: UpgradeableLine}
    z_r = PSI.get_variable(container, BranchRatingUpgradeVariable(), T)
    z_s = PSI.get_variable(container, BranchSusceptanceUpgradeVariable(), T)
    return base_rating + upgrade.emergency_rating_addition * z_r[name, t] +
           upgrade.susceptance_emergency_rating_addition * z_s[name, t]
end

function PSI.add_constraints!(
    container::PSI.OptimizationContainer,
    cons_type::Type{PSI.FlowRateConstraint},
    devices::IS.FlattenIteratorWrapper{T},
    device_model::PSI.DeviceModel{T, StaticBranchUpgrade},
    network_model::PSI.NetworkModel{<:PSI.AbstractPTDFModel},
) where {T <: UpgradeableLine}
    time_steps = PSI.get_time_steps(container)
    net_reduction_data = PSI.get_network_reduction(network_model)
    reduced_branch_tracker = PSI.get_reduced_branch_tracker(network_model)
    branch_names = PSI.get_branch_argument_constraint_axis(
        net_reduction_data,
        reduced_branch_tracker,
        devices,
        cons_type,
    )
    all_branch_maps_by_type = PNM.get_all_branch_maps_by_type(net_reduction_data)
    con_lb = PSI.add_constraints_container!(
        container,
        cons_type(),
        T,
        branch_names,
        time_steps;
        meta = "lb",
    )
    con_ub = PSI.add_constraints_container!(
        container,
        cons_type(),
        T,
        branch_names,
        time_steps;
        meta = "ub",
    )
    flow = PSI.get_expression(container, PSI.PTDFBranchFlow(), T)
    upgrades = get_branch_upgrades(devices)
    jump_model = PSI.get_jump_model(container)
    for (name, (arc, reduction)) in
        PSI.get_constraint_map_by_type(reduced_branch_tracker)[PSI.FlowRateConstraint][T]
        reduction_entry = all_branch_maps_by_type[reduction][T][arc]
        base_rating = PSI.min_max_flow_limits(reduction_entry, device_model).max
        for t in time_steps
            rating = if haskey(upgrades, name)
                _branch_upgrade_rating(container, T, upgrades[name], name, t, base_rating)
            else
                base_rating
            end
            con_ub[name, t] = JuMP.@constraint(jump_model, flow[name, t] - rating <= 0.0)
            con_lb[name, t] = JuMP.@constraint(jump_model, flow[name, t] + rating >= 0.0)
        end
    end
    return
end

function _add_branch_upgrade_flows_to_post_contingency_expressions!(
    container::PSI.OptimizationContainer,
    ::Type{V},
    upgrades::Dict{Tuple{DataType, String}, BranchUpgrade},
    resolved::Vector{
        Pair{Base.UUID, Vector{Tuple{DataType, String, Tuple{Int, Int}, String}}},
    },
) where {V <: UpgradeableLine}
    expressions = PSI.get_expression(container, PSI.PostContingencyBranchFlow(), V)
    for (uuid, entries) in resolved
        outage_id = string(uuid)
        for (entry_type, name, _, _) in entries
            _is_branch_upgrade_entry(entry_type, name, upgrades) || continue
            upgrade_flow =
                PSI.get_variable(container, BranchUpgradeFlowVariable(), entry_type)
            for t in PSI.get_time_steps(container)
                JuMP.add_to_expression!(
                    expressions[outage_id, name, t],
                    upgrade_flow[name, t],
                )
            end
        end
    end
    return
end

function _remove_branch_upgrade_entries(
    resolved::Vector{
        Pair{Base.UUID, Vector{Tuple{DataType, String, Tuple{Int, Int}, String}}},
    },
    upgrades::Dict{Tuple{DataType, String}, BranchUpgrade},
)
    return Pair{Base.UUID, Vector{Tuple{DataType, String, Tuple{Int, Int}, String}}}[
        uuid => filter(e -> !_is_branch_upgrade_entry(e[1], e[2], upgrades), entries)
        for (uuid, entries) in resolved
    ]
end

function _add_branch_upgrade_post_contingency_constraints!(
    container::PSI.OptimizationContainer,
    ::Type{V},
    network_model::PSI.NetworkModel{<:PSI.AbstractPTDFModel},
    upgrades::Dict{Tuple{DataType, String}, BranchUpgrade},
    resolved::Vector{
        Pair{Base.UUID, Vector{Tuple{DataType, String, Tuple{Int, Int}, String}}},
    },
) where {V <: UpgradeableLine}
    jump_model = PSI.get_jump_model(container)
    all_branch_maps_by_type =
        PNM.get_all_branch_maps_by_type(PSI.get_network_reduction(network_model))
    con_lb = PSI.get_constraint(
        container,
        PSI.PostContingencyFlowRateConstraint(),
        V,
        "lb",
    )
    con_ub = PSI.get_constraint(
        container,
        PSI.PostContingencyFlowRateConstraint(),
        V,
        "ub",
    )
    expressions = PSI.get_expression(container, PSI.PostContingencyBranchFlow(), V)
    for (uuid, entries) in resolved
        outage_id = string(uuid)
        for (entry_type, name, arc, reduction_kind) in entries
            _is_branch_upgrade_entry(entry_type, name, upgrades) || continue
            line = all_branch_maps_by_type[reduction_kind][entry_type][arc]
            base_rating = PNM.get_equivalent_emergency_rating(line)
            for t in PSI.get_time_steps(container)
                rating = _branch_upgrade_emergency_rating(
                    container,
                    entry_type,
                    upgrades[(entry_type, name)],
                    name,
                    t,
                    base_rating,
                )
                con_ub[outage_id, name, t] = JuMP.@constraint(
                    jump_model,
                    expressions[outage_id, name, t] - rating <= 0.0
                )
                con_lb[outage_id, name, t] = JuMP.@constraint(
                    jump_model,
                    expressions[outage_id, name, t] + rating >= 0.0
                )
            end
        end
    end
    return
end

function PSI.objective_function!(
    container::PSI.OptimizationContainer,
    devices::IS.FlattenIteratorWrapper{T},
    ::PSI.DeviceModel{T, StaticBranchUpgrade},
    ::Type{<:PSI.AbstractPTDFModel},
) where {T <: UpgradeableLine}
    z_r = PSI.get_variable(container, BranchRatingUpgradeVariable(), T)
    z_s = PSI.get_variable(container, BranchSusceptanceUpgradeVariable(), T)
    t = first(PSI.get_time_steps(container))
    for (name, upgrade) in get_branch_upgrades(devices)
        PSI.add_to_objective_invariant_expression!(
            container,
            upgrade.cost * z_r[name, t] + upgrade.susceptance_cost * z_s[name, t],
        )
    end
    return
end

function PSI.construct_device!(
    container::PSI.OptimizationContainer,
    sys::PSY.System,
    ::PSI.ArgumentConstructStage,
    device_model::PSI.DeviceModel{T, StaticBranchUpgrade},
    network_model::PSI.NetworkModel{<:PSI.AbstractPTDFModel},
) where {T <: UpgradeableLine}
    devices = PSI.get_available_components(device_model, sys)
    candidates = _check_branch_upgrade_network(
        PSI.get_network_reduction(network_model),
        _get_branch_upgrade_candidates(devices),
    )
    _check_branch_upgrade_outage_ownership(sys, candidates)
    names = PSY.get_name.(candidates)
    _add_branch_upgrade_decision_variables!(container, BranchRatingUpgradeVariable, T, names)
    _add_branch_upgrade_decision_variables!(
        container,
        BranchSusceptanceUpgradeVariable,
        T,
        names,
    )
    _add_branch_upgrade_flow_variables!(container, T, names)
    _add_branch_upgrade_injections!(container, candidates, network_model)
    _add_branch_upgrade_flows_to_existing_ptdf_expressions!(
        container,
        candidates,
        network_model,
    )
    return
end

function PSI.construct_device!(
    container::PSI.OptimizationContainer,
    sys::PSY.System,
    ::PSI.ModelConstructStage,
    device_model::PSI.DeviceModel{T, StaticBranchUpgrade},
    network_model::PSI.NetworkModel{N},
) where {T <: UpgradeableLine, N <: PSI.AbstractPTDFModel}
    devices = PSI.get_available_components(device_model, sys)
    upgrades = get_branch_upgrades(devices)
    candidates = _get_branch_upgrade_candidates(devices)

    PSI.add_expressions!(
        container,
        PSI.PTDFBranchFlow,
        devices,
        device_model,
        network_model,
    )
    _add_branch_upgrade_flow_constraints!(container, candidates, upgrades)
    _add_branch_upgrade_flows_to_ptdf_expressions!(container, candidates)
    PSI.add_constraints!(
        container,
        PSI.FlowRateConstraint,
        devices,
        device_model,
        network_model,
    )
    PSI.objective_function!(container, devices, device_model, N)

    modeled_upgrades = _get_modeled_branch_upgrades(container, sys)
    resolved =
        PSI._resolve_monitored_arcs(device_model, PSI.get_network_reduction(network_model))
    PSI.add_post_contingency_flow_expressions!(
        container,
        PSI.PostContingencyBranchFlow,
        device_model,
        network_model,
        resolved,
    )
    _add_branch_upgrade_flows_to_post_contingency_expressions!(
        container,
        T,
        modeled_upgrades,
        resolved,
    )
    PSI.add_constraints!(
        container,
        PSI.PostContingencyFlowRateConstraint,
        device_model,
        network_model,
        _remove_branch_upgrade_entries(resolved, modeled_upgrades),
    )
    _add_branch_upgrade_post_contingency_constraints!(
        container,
        T,
        network_model,
        modeled_upgrades,
        resolved,
    )
    return
end

function PSI.update_coefficient_bounds(
    v::PSI.ConstraintBounds,
    constraint::JuMP.VectorConstraint{<:Any, <:JuMP.MOI.Indicator},
    idx,
)
    PSI.update_numerical_bounds(v.coefficient, constraint.func[2], idx)
    return
end

function PSI.update_rhs_bounds(
    v::PSI.ConstraintBounds,
    constraint::JuMP.VectorConstraint{<:Any, <:JuMP.MOI.Indicator},
    idx,
)
    PSI.update_numerical_bounds(v.rhs, constraint.set.set, idx)
    return
end
