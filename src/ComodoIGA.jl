module ComodoIGA

## use the packages
using Comodo
using Comodo.GeometryBasics
using Ferrite
using FerriteIGA
using GLMakie
using FerriteGismo
using OhMyThreads, TaskLocalValues

## export the packages
export Comodo
export GeometryBasics
export Ferrite
export FerriteIGA
export GLMakie
export FerriteGismo
export OhMyThreads, TaskLocalValues 
 
include("functions.jl")


function ComodoIGA_dir()
    joinpath(@__DIR__, "..")
end
export ComodoIGA_dir
end