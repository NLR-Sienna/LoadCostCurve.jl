import PowerSimulations as PSI
import PowerSystems as PSY
import InfrastructureSystems as IS
import PowerModels as PM

Base.@kwdef mutable struct LoadGrowthSite <: PSY.StaticLoad
    name::String
    available::Bool
    bus::PSY.ACBus
    base_power::Float64
    active_power::Float64 = 0.0
    reactive_power::Float64 = 0.0
    max_active_power::Float64 = 0.0
    max_reactive_power::Float64 = 0.0
    conformity::PSY.LoadConformity = PSY.LoadConformity.UNDEFINED
    services::Vector{PSY.Service} = PSY.Device[]
    dynamic_injector::Union{Nothing, PSY.DynamicInjection} = nothing
    ext::Dict{String, Any} = Dict{String, Any}()
    internal::IS.InfrastructureSystemsInternal = IS.InfrastructureSystemsInternal()
end

for f in (
    :name,
    :available,
    :bus,
    :base_power,
    :conformity,
    :services,
    :dynamic_injector,
    :ext,
    :internal,
)
    @eval PSY.$(Symbol(:get_, f))(d::LoadGrowthSite) = d.$f
end
for f in (:active_power, :reactive_power, :max_active_power, :max_reactive_power)
    @eval PSY.$(Symbol(:get_, f))(d::LoadGrowthSite) =
        PSY.get_value(d, Val($(QuoteNode(f))), Val(:mva))
end

struct PowerLoadGrowth <: PSI.AbstractLoadFormulation end

PSI.get_variable_upper_bound(
    ::PSI.ActivePowerVariable,
    ::LoadGrowthSite,
    ::PowerLoadGrowth,
) = nothing

function PSI.construct_device!(
    container::PSI.OptimizationContainer,
    sys::PSY.System,
    ::PSI.ArgumentConstructStage,
    model::PSI.DeviceModel{LoadGrowthSite, PowerLoadGrowth},
    network_model::PSI.NetworkModel{<:PM.AbstractActivePowerModel},
)
    devices = PSI.get_available_components(model, sys)
    PSI.add_variables!(container, PSI.ActivePowerVariable, devices, PowerLoadGrowth())
    PSI.add_to_expression!(
        container,
        PSI.ActivePowerBalance,
        PSI.ActivePowerVariable,
        devices,
        model,
        network_model,
    )
    return
end

PSI.construct_device!(
    ::PSI.OptimizationContainer,
    ::PSY.System,
    ::PSI.ModelConstructStage,
    ::PSI.DeviceModel{LoadGrowthSite, PowerLoadGrowth},
    ::PSI.NetworkModel{<:PM.AbstractActivePowerModel},
) = nothing
