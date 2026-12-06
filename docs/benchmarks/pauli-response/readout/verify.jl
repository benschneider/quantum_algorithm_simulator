using PauliPropagation
const PP = PauliPropagation

function stringargs(words)
    [Symbol(string(first(w))) for w in words], [1+parse(Int,w[2:end]) for w in words]
end
function parseprogram(lines)
    n = parse(Int,lines[1])
    obs = PauliString(n,stringargs(split(lines[2]))...)
    c = PP.Gate[]
    slots = Int[]
    scales = Float64[]
    for line in lines[3:end]
        v = split(line)
        i = 1+parse(Int,v[2])
        if v[1]=="R"
            push!(slots,i)
            push!(scales,parse(Float64,v[3]))
            gate = PauliRotation(stringargs(v[4:end])...)
        elseif v[1]=="D"
            gate = PP.toschrodinger(CliffordGate(:S,i))
        elseif v[1]=="C"
            gate = CliffordGate(:CNOT,[i,1+parse(Int,v[3])])
        else
            gate = CliffordGate(Symbol(v[1]),i)
        end
        push!(c,gate)
    end
    (c,obs,slots,scales)
end

# Check each nontrivial Walsh moment of the designed measurement.
function verify(dir)
    c,obs,slots,scales=parseprogram(readlines(joinpath(dir,"g")))
    points=[parse.(Float64,split(v)) for v in readlines(joinpath(dir,"p"))]
    for line in readlines(joinpath(dir,"queries"))
        o=VectorPauliSum(PauliString(obs.nqubits,stringargs(split(line))...))
        for p in points
            v,d=rewindgradient(c,o,p[slots].*scales,overlapwithzero;min_abs_coeff=0.,thread=false)
            grad=zeros(length(p))
            for j in eachindex(d)
                grad[slots[j]]+=d[j]*scales[j]
            end
            println(join([v,grad...]," "))
        end
    end
end
verify(ARGS[1])
