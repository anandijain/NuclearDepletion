using OrdinaryDiffEq
using LinearAlgebra, JSON3, DynamicQuantities, ModelingToolkit, SparseArrays
using ModelingToolkit: t_nounits as t, D_nounits as D
using DynamicQuantities.Constants
using Catlab.Graphs
using Catlab.Theories, Catlab.CategoricalAlgebra
UNSUPPORTED_MODES = Set(["SF", "εSF", "B-SF", "NE", "MG", "SI", "IT"])

Base.haskey(k) = v -> Base.haskey(v, k)
Base.getproperty(k) = v -> Base.getproperty(v, k)
hl_to_decay(t12) = log(2) / t12

plank = Constants.h
hbar = Constants.hbar
hbar |> us"Constants.MeV*s"
j = JSON3.read(read("data/nudat.json"))
js = cv(j)
num_isotopes = length(j)
za_name_ps = [(v.z, v.a) => v.name for v in js]
name_za_ps = reverse.(za_name_ps)
zanamed = Dict(za_name_ps)
namezad = Dict(name_za_ps)
bi = j["210Bi"]
ls = bi.levels

levels = map(x -> x.levels, values(j))
nlevels = length.(levels)
nleveltly = tally(nlevels)
ne_ls = filter(!isempty, levels)
len2 = ne_ls[102]
vvj = map(collect, ne_ls)
flat_lvls = vcat(vvj...)

has_hl_lvls = filter(haskey(:halflife), flat_lvls)
no_hl_lvls = filter(!haskey(:halflife), flat_lvls)
has_hl_unit_lvls = filter(x -> haskey(x.halflife, :unit), has_hl_lvls)
hl_unit_tly = tally(map(x -> x.halflife.unit, has_hl_unit_lvls))

filter(x -> !haskey(x, :halflife) & !haskey(x, :decayModes), flat_lvls)

tally(map(x -> haskey(x, :halflife), flat_lvls))
# there are 223 "levels" with no halflife field 

tally(levels)
dms_from_level(l) = map(x -> x.mode, l.decayModes.observed)
# for l in flat_lvls
#     if l.energy.value != 0 && haskey(l, :decayModes) && ("IT" ∈ dms_from_level(l))
#         push!(gnd_state_its, l)
#     end
# end

# findall(x->length(x.levels) == 4, j)
# findall(x->!haskey(x, ))

decaymodes = []
ev_halflifes = []
no_hl = []
nolvls = []
gnd_state_its = []
no_dm_yes_hl = []
for (i, (k, v)) in enumerate(j)
    lvls = v.levels
    if length(lvls) == 0
        push!(nolvls, v)
    end
    for l in lvls
        if !haskey(l, :decayModes) && haskey(l, :halflife) && l.halflife.value != "STABLE"
            push!(no_dm_yes_hl, v)
        end
        if l.energy.value == 0 && haskey(l, :decayModes) && ("IT" ∈ dms_from_level(l))
            push!(gnd_state_its, v)
        end
        if !haskey(l, :halflife)
            @info k
            push!(no_hl, v)
        end
        if !haskey(l, :decayModes)
            @info k, l.halflife
            continue
        end
        dms = l.decayModes.observed
        # if endswith(l.halflife.unit, "eV")
        #     push!(ev_halflifes, v)
        # end

        for dm in dms
            push!(decaymodes, dm.mode)
        end
    end
end

# this works properly 
# hl_to_decay(Inf*u"s")
function parse_hl_from_level(l)
    if !haskey(l, :halflife)
        if haskey(l, :decayModes)
            return 0 * u"s"
        else
            # @info "what" # this branch doesnt actually occur 
            return Inf * u"s"
        end
    end
    hlj = l.halflife
    if hlj.value == "STABLE"
        hl = Inf * u"s"
    else
        if occursin("eV", hlj.unit)
            hl = 0 * u"s"
        else
            if hlj.unit == "m"
                hl = hlj.value * uparse("min")
            elseif hlj.unit == "y"
                hl = hlj.value * uparse("yr")
            else
                hl = hlj.value * uparse(hlj.unit)
            end
        end
    end
    return hl
end



parse_hl_from_level.(flat_lvls)

function heavy_daughter(Z, A, mode)
    # Fission / generic clusters → no unique daughter
    if mode in UNSUPPORTED_MODES
        return nothing
    end

    # Pure beta / EC
    if mode == "β⁻"
        return (Z + 1, A)
    elseif mode == "ε" || mode == "ε+β+"
        return (Z - 1, A)
    elseif mode == "2β⁻"
        return (Z + 2, A)
    end

    # Alpha
    if mode == "ɑ"
        return (Z - 2, A - 4)
    end

    # Neutron emission
    if mode == "n"
        return (Z, A - 1)
    elseif mode == "2n"
        return (Z, A - 2)
    end

    # Proton emission
    if mode == "p"
        return (Z - 1, A - 1)
    elseif mode == "2p"
        return (Z - 2, A - 2)
    elseif mode == "3P"
        return (Z - 3, A - 3)
    end

    # Beta-delayed neutrons
    if mode == "β⁻n"
        return (Z + 1, A - 1)
    elseif mode == "β⁻2n"
        return (Z + 1, A - 2)
    elseif mode == "β⁻3n"
        return (Z + 1, A - 3)
    elseif mode == "β⁻4n"
        return (Z + 1, A - 4)
    end

    # Beta-delayed alpha
    if mode == "β⁻ɑ"
        # β⁻: (Z+1,A) then α: (Z-1,A-4)
        return (Z - 1, A - 4)
    end

    # EC + particles
    if mode == "εp"
        # EC: (Z-1,A) then p
        return (Z - 2, A - 1)
    elseif mode == "ε2p"
        return (Z - 3, A - 2)
    elseif mode == "ε3p"
        return (Z - 4, A - 3)
    elseif mode == "εɑ"
        # EC: (Z-1,A) then α
        return (Z - 3, A - 4)
    elseif mode == "εɑp"
        # EC: (Z-1,A) → α: (Z-3,A-4) → p: (Z-4,A-5)
        return (Z - 4, A - 5)
    end

    # Cluster emission (explicit A)
    if mode == "14C"
        return (Z - 6, A - 14)
    elseif mode == "20O"
        return (Z - 8, A - 20)
    elseif mode == "20NE"
        return (Z - 10, A - 20)
    elseif mode == "22NE"
        return (Z - 10, A - 22)
    elseif mode == "24NE"
        return (Z - 10, A - 24)
    elseif mode == "25NE"
        return (Z - 10, A - 25)
    elseif mode == "28MG"
        return (Z - 12, A - 28)
    elseif mode == "34SI"
        return (Z - 14, A - 34)
    end

    error("Unhandled decay mode: $mode")
end

v = js[100]
heavy_daughter(v.z, v.a, v.levels[1].decayModes.observed[1].mode)



struct DecayEdge
    parent_name::String
    daughter_Z::Int
    daughter_A::Int
    branch::Float64   # 0–1
    mode::String
end

function edges_from_level(v, l)
    # no decay info at all
    if !haskey(l, :decayModes)
        return DecayEdge[]
    end

    Z = Int(v.z)
    A = Int(v.a)
    obs = l.decayModes.observed

    # 1. gather only modes we will keep as edges
    kept = NamedTuple[]
    for dm in obs
        mode = String(dm.mode)

        # skip SF, NE, MG, SI, IT, ...
        if mode in UNSUPPORTED_MODES
            continue
        end

        d = heavy_daughter(Z, A, mode)
        d === nothing && continue

        # value is usually %; treat missing as 0
        val = haskey(dm, :value) ? Float64(dm.value) : 0.0
        push!(kept, (dm=dm, mode=mode, daughter=d, raw=val))
    end

    # nothing usable → no edges
    if isempty(kept)
        return DecayEdge[]
    end

    # 2. normalize over kept modes
    sum_raw = sum(k.raw for k in kept)
    if sum_raw <= 0
        # all zero / missing intensities; safest is to give up
        return DecayEdge[]
    end

    edges = DecayEdge[]
    parent_name = String(v.name)

    for k in kept
        Z2, A2 = k.daughter
        br = k.raw / sum_raw      # normalized 0–1 over kept modes

        push!(edges, DecayEdge(parent_name, Z2, A2, br, k.mode))
    end

    return edges
end


data = []
for (k, v) in j
    if isempty(v.levels)
        d = k => (v.z, v.a, Inf * u"s", DecayEdge[])
        push!(data, d)
        continue
    end
    l = v.levels[1] # 
    @assert l.energy.value == 0

    hl = parse_hl_from_level(l)
    edges = edges_from_level(v, l)

    d = k => (v.z, v.a, hl, edges)
    push!(data, d)
end
dd = Dict(data)

name_nodes = []


@present SchLWGraph <: SchGraph begin
    Label::AttrType
    label::Attr(V, Label)
    Weight::AttrType
    weight::Attr(E, Weight)
end

@acset_type LWGraph(SchLWGraph, index=[:src, :tgt]) <: AbstractWeightedGraph

LWGraph{Tuple{Int,Int},Number}(0)
const NucGraph = LWGraph{Tuple{Int,Int},Number}

to_graph(g::NucGraph) = begin
    h = Graph(nparts(g, :V))
    for e in edges(g)
        add_edge!(h, g[e, :src], g[e, :tgt])
    end
    return h
end

# g = @acset NucGraph begin
#     V = 4
#     E = 4
#     src = [1, 1, 2, 3]
#     tgt = [2, 3, 4, 4]
#     label = [(82, 210), (83, 210), (84, 210), (82, 206)]
#     weight = [1e-6, 2e-6, 3e-6, 4e-6]   # decay rates
# end
# to_graph(g)
za_to_vertex = Dict{Tuple{Int,Int}, Int}()
g = NucGraph()
for (k, v) in data
    vtx = add_vertex!(g; label=(v[1],v[2]))
    za_to_vertex[(v[1], v[2])] = vtx
end

for (k,v) in data
    lambda = hl_to_decay(v[3])
    for e in v[4]
        src = za_to_vertex[(v[1],v[2])]
        # tgt = za_to_vertex[(e.daughter_Z, e.daughter_A)]
        tgt = get(za_to_vertex, (e.daughter_Z, e.daughter_A), nothing)
        if isnothing(tgt) 
            # [ Info: (107, 278, 1140.0 s, DecayEdge[DecayEdge("278Bh", 105, 274, 1.0, "ɑ")])
            #  is the only one 
            @info v
            continue
        end
        w = lambda*e.branch
        !isfinite(w) && continue 
        add_edge!(g, src,tgt; weight = w) 
    end
end

A = zeros(nv(g), nv(g))
for e in 1:nparts(g, :E)
    i = g[e,:src]
    j = g[e, :tgt]
    w = ustrip(g[e, :weight])
    A[i,i] -= w
    A[j,i] += w
end

@assert all(isapprox(0;atol=1e-13), sum(A,dims=1))
# there shouldnt be and nonzero entries above the diagonal right
sparse(A)
E = eigen(A)

nvars = nv(g)
# @variables X(t)[1:nvars]
@mtkmodel Depletion begin
    @parameters begin
       Q[1:nvars, 1:nvars] 
    end
    @variables begin
        X(t)[1:nvars] = 1.0
    end
    @equations begin
        D(X) ~ Q * X
    end
end

# runs indefinitely
# @mtkcompile depl = Depletion(;Q=A)
# prob = ODEProblem(depl, [], (0.0, 10.0), [])
# sol = solve(prob)

function f(du, u, p, t)
    du .= p * u
end
prob = ODEProblem(f,ones(nvars), (0, 10), A)
@mtkcompile sys = modelingtoolkitize(prob);
sparseprob = ODEProblem(sys, Pair[], (0.0, 11.5), jac=true, sparse=true)
sol = solve(prob)