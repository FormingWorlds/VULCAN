"""
Write the saturation tables in `thermo/saturation/` from the functions of AGNI, and
`agni_saturation.csv` with pressures between their rows for the tests.

    julia --project=<AGNI folder> tools/saturation_tables.jl <AGNI folder> <output folder>

The AGNI folder is a git checkout with its packages installed and the files of
`res/thermodynamics`. The script loads the module `species` alone, so SOCRATES is not needed.
Each file has the temperature [K], log10 of the saturation pressure [Pa] and the heat of
evaporation or sublimation [J kg-1], from 100 K to the last temperature at which AGNI lets the
gas condense. VULCAN reads them in `src/vulcan/saturation.py`.
"""

using Printf, Random, SHA

const AGNI_DIR, OUT_DIR = abspath.(ARGS)
for file in ("interface/blake", "phys/consts", "phys/formulae", "interface/style", "phys/species")
    include(joinpath(AGNI_DIR, "src", "$file.jl"))
end

const T_FIRST = 100.0
# largest step of the table [K] per gas
const STEPS = ("H2O" => 0.5, "NH3" => 0.5, "H2S" => 0.5, "S2" => 1.0, "S8" => 0.5)
const TOLERANCE = 2e-4  # largest error of ln p between 2 rows
# bends of the curves [K], where the sampled temperatures of the tests are close together
const BENDS = Dict("H2O" => [273.16], "NH3" => [195.495], "H2S" => [126.2, 187.7],
                   "S2" => [218.7, 413.1, 717.2, 1263.0], "S8" => [152.1, 413.1])

"""
Temperatures of a table [K]: every `step`, the triple point, and every 0.1 K in the last 12 K,
where the heat of evaporation falls to 0. Where the curve bends, 2 rows get a row between them
until ln p, linear in 1/T as in VULCAN, is right within `TOLERANCE`.
"""
function knots(gas, step)
    ln_p(t) = log(species.get_Psat(gas, t))
    rows = [T_FIRST:step:gas.T_crit; gas.T_crit-12:0.1:gas.T_crit; gas.T_trip; gas.T_crit]
    rows, i = filter(>=(T_FIRST), sort(unique(round.(rows, digits=4)))), 1
    while i < length(rows)
        a, b = rows[i], rows[i+1]
        wrong = any(range(a, b, 11)) do t
            linear = ln_p(a) + (ln_p(b) - ln_p(a)) * (1/a - 1/t) / (1/a - 1/b)
            !(abs(linear - ln_p(t)) <= TOLERANCE)  # NaN is wrong too
        end
        if !wrong
            i += 1
        elseif b - a > 0.001
            insert!(rows, i + 1, round((a + b) / 2, digits=4))
        else
            error("ln p between $a and $b K stays wrong by more than $TOLERANCE")
        end
    end
    return rows
end

"""
Temperatures [K] between the rows: 100 spread over the table, 100 in random pairs of rows,
which gives more of them to the bends, and 10 from 0.45 K below to 0.45 K above each bend.
"""
function between(rows, bends, rng)
    i = rand(rng, 1:length(rows)-1, 100)
    spread = rows[1] .+ (rows[end] - rows[1]) .* rand(rng, 100)
    near = [bend + step for bend in bends for step in range(-0.45, 0.45, 10)]
    return round.([spread; rows[i] .+ rand(rng, 100) .* (rows[i.+1] .- rows[i]); near], digits=5)
end

commit = readchomp(`git -C $AGNI_DIR rev-parse HEAD`)
isempty(readchomp(`git -C $AGNI_DIR status --porcelain -- src`)) || error("AGNI has changed files")
data = joinpath(AGNI_DIR, "res", "thermodynamics")
samples, tables = IOBuffer(), Dict{String,String}()  # written once all gases are done
println(samples, "# get_Psat of AGNI, commit $commit, between the rows of thermo/saturation/")
println(samples, "gas,T [K],p [Pa]")
rng = MersenneTwister(2026)
for (name, step) in STEPS
    gas = species.load_gas(data, name, true, false)
    gas.fail && error("AGNI cannot load $name")
    temperatures = knots(gas, step)
    rows = join((@sprintf("%.8g,%.8g,%.8g\n", t, log10(species.get_Psat(gas, t)),
                          species.get_Lv(gas, t)) for t in temperatures))
    for t in between(temperatures, BENDS[name], rng)
        @printf(samples, "%s,%.8g,%.8g\n", name, t, species.get_Psat(gas, t))
    end
    tables["$name.csv"] = sprint() do io
        println(io, "# Saturation pressure and heat of evaporation of $name over its liquid and its ice")
        println(io, "# Source: get_Psat and get_Lv of AGNI, https://github.com/nichollsh/AGNI, commit $commit")
        println(io, "# Data of AGNI: $name.nc, SHA-256 $(bytes2hex(open(sha256, joinpath(data, "$name.nc"))))")
        println(io, "# Written by tools/saturation_tables.jl. SHA-256 of the rows: $(bytes2hex(sha256(rows)))")
        println(io, "# $name does not condense above the last temperature.")
        println(io, "T [K],log10(p [Pa]),L [J/kg]")
        print(io, rows)
    end
end
tables["agni_saturation.csv"] = String(take!(samples))
foreach(((file, text),) -> write(joinpath(OUT_DIR, file), text), tables)
