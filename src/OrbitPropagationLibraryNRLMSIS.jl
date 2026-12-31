module OrbitPropagationLibraryNRLMSIS

using StaticArrays
using FileIO, JLD2
using OrbitPropagationLibrarySOFA

export OplMsis_Switches, OplMsis_Input, OplMsis_Output
export getMsisSwitches, getMsisInput, getMsisOutput
export getDensity, gtd7!, gtd7d!
export getF107, getF107a, getApAvg, getAp, getApInput

include("Constants.jl")
include("CommonBlocks.jl")
include("Interfaces.jl")
include("Utils.jl")
include("Core.jl")
include("AtmosphericData.jl")
include("AtmosphericPhysics.jl")

end
