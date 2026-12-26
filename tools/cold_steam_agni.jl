"""
Water of a cold steam atmosphere after the rainout of AGNI, for `tests/test_column_runs.py`.

    julia --project=<AGNI folder> tools/cold_steam_agni.jl <AGNI folder> <output file>

50 % steam in H2 above a surface at 200 bar and 600 K. The temperature falls as a power of the
pressure to 200 K and is constant above, up to 0.1 bar. AGNI sets its own grid, so it runs with 2,000
layers and its water is interpolated, ln x in ln p, to the 38 layers of the VULCAN run.
"""

using AGNI, Printf

const ROOT, OUT = abspath.(ARGS)
p = 10.0 .^ range(log10(2e7), 4, 38)                # layers of VULCAN [Pa], from the surface up
trap = 28                                           # the lowest of them at 200 K
temperature(q) = max(200.0 * (q / p[trap])^(log(3) / log(p[1] / p[trap])), 200.0)  # [K]

atmos = atmosphere.Atmos_t()
atmosphere.setup!(atmos, ROOT, mktempdir(), "greygas", 1000.0, 1.0, 0.0, 60.0, 600.0, 10.0, 6.37e6,
                  2000, p[1] / 1e5, p[end] / 1e5, Dict("H2O" => 0.5, "H2" => 0.5), "",
                  condensates=["H2O"], real_gas=false, thermo_functions=true, coldtrap=true)
atmosphere.allocate!(atmos, "")
atmos.tmp .= temperature.(atmos.p)
chemistry.calc_composition!(atmos, false, false, true)

function water(q)
    j = clamp(searchsortedlast(atmos.p, q), 1, length(atmos.p) - 1)
    f = clamp(log(q / atmos.p[j]) / log(atmos.p[j+1] / atmos.p[j]), 0, 1)
    x = atmos.gas_vmr["H2O"]
    return x[j]^(1 - f) * x[j+1]^f
end

commit = readchomp(`git -C $ROOT rev-parse HEAD`)
open(OUT, "w") do io
    println(io, "# Water after the rainout of AGNI, https://github.com/nichollsh/AGNI, commit $commit")
    println(io, "# Written by tools/cold_steam_agni.jl")
    println(io, "p [Pa],T [K],x(H2O)")
    for q in p
        @printf(io, "%.10g,%.8g,%.8g\n", q, temperature(q), water(q))
    end
end
