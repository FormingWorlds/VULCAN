"""
Write the saturation tables in `thermo/saturation/` from the functions of AGNI.

    julia --project=<AGNI folder> tools/saturation_tables.jl <AGNI folder> <output folder>

The AGNI folder is a git checkout with its packages installed and the files of
`res/thermodynamics`. The script loads the module `species` alone, so SOCRATES is not needed.
Each file has the temperature [K], log10 of the saturation pressure [Pa] and the heat of
evaporation or sublimation [J kg-1], from 100 K to the last temperature at which AGNI lets the
gas condense. VULCAN reads them in `src/vulcan/saturation.py`.
"""

using Printf, SHA

const AGNI_DIR, OUT_DIR = abspath.(ARGS)
for file in ("interface/blake", "phys/consts", "phys/formulae", "interface/style", "phys/species")
    include(joinpath(AGNI_DIR, "src", "$file.jl"))
end

const T_FIRST = 100.0
# step of the table [K] per gas
const STEPS = ("H2O" => 0.5, "NH3" => 0.5, "H2S" => 0.5, "S2" => 1.0, "S8" => 0.5)

"""
Temperatures of a table [K], with 0.1 K steps where a curve bends: at the triple point, at
the end of the S2 data (717 K) and in the last 12 K, where the heat of evaporation falls to 0.
"""
function knots(gas, step)
    dense = [gas.T_trip-1:0.1:gas.T_trip+1; gas.T_crit-12:0.1:gas.T_crit]
    gas.formula == "S2" && append!(dense, [716:0.1:719; species.TMP_FADE_S2])
    all = [T_FIRST:step:gas.T_crit; dense; gas.T_trip; gas.T_crit]
    return sort(unique(round.(filter(t -> T_FIRST <= t <= gas.T_crit, all), digits=4)))
end

commit = readchomp(`git -C $AGNI_DIR rev-parse HEAD`)
isempty(readchomp(`git -C $AGNI_DIR status --porcelain -- src`)) || error("AGNI has changed files")
data = joinpath(AGNI_DIR, "res", "thermodynamics")
for (name, step) in STEPS
    gas = species.load_gas(data, name, true, false)
    gas.fail && error("AGNI cannot load $name")
    rows = join((@sprintf("%.8g,%.8g,%.8g\n", t, log10(species.get_Psat(gas, t)),
                          species.get_Lv(gas, t)) for t in knots(gas, step)))
    open(joinpath(OUT_DIR, "$name.csv"), "w") do io
        println(io, "# Saturation pressure and heat of evaporation of $name over its liquid and its ice")
        println(io, "# Source: get_Psat and get_Lv of AGNI, https://github.com/nichollsh/AGNI, commit $commit")
        println(io, "# Data of AGNI: $name.nc, SHA-256 $(bytes2hex(open(sha256, joinpath(data, "$name.nc"))))")
        println(io, "# Written by tools/saturation_tables.jl. SHA-256 of the rows: $(bytes2hex(sha256(rows)))")
        println(io, "# $name does not condense above the last temperature.")
        println(io, "T [K],log10(p [Pa]),L [J/kg]")
        print(io, rows)
    end
end
