# SVG figure for the U-scan: one panel per U, OSEE vs t at the mid cut,
# ED (solid black) vs χ=50 (orange) vs χ=100 (blue).
function plot_U_scan_svg(rows, path)
    US = sort(collect(unique(r.U for r in rows)))
    CHIS = sort(collect(unique(r.chi for r in rows)))
    ts = sort(collect(unique(r.t for r in rows)))
    smid = maximum(Int, r.s for r in rows) ÷ 2          # mid cut
    getr(U, chi, t) = only(r for r in rows if r.U == U && r.chi == chi && r.t == t && r.s == smid)

    W, H = 940, 260
    panels = length(US)
    pw, ph = 200, 170
    mB = 40
    colors = Dict(chi => (chi == CHIS[1] ? "#ff7f0e" : "#1f77b4") for chi in CHIS)

    ymin = 0.0
    ymax = maximum(max(r.mps, r.ed) for r in rows) * 1.15

    io = IOBuffer()
    println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="$W" height="$H" font-family="sans-serif" font-size="12">""")
    println(io, """<rect width="$W" height="$H" fill="white"/>""")
    println(io, """<text x="$(W/2)" y="18" text-anchor="middle" font-weight="bold">Zero-T quench (Γ=0.1, K=4, half-filled εd=−U/2): OSEE vs t at cut s=$smid — ED vs TDVP2 χ</text>""")

    for (p, U) in enumerate(US)
        x0 = 20 + (p - 1) * (pw + 12)
        sy(y) = 40 + ph * (1 - y / ymax)
        sx(t) = x0 + pw * (t - ts[1]) / (ts[end] - ts[1])
        println(io, """<text x="$(x0+pw/2)" y="34" text-anchor="middle">U=$U (εd=$(-U/2))</text>""")
        println(io, """<line x1="$x0" y1="$(40+ph)" x2="$(x0+pw)" y2="$(40+ph)" stroke="black"/>""")
        println(io, """<line x1="$x0" y1="40" x2="$x0" y2="$(40+ph)" stroke="black"/>""")
        for tv in range(ts[1], ts[end]; length = 5)
            xx = sx(tv)
            println(io, """<line x1="$xx" y1="$(40+ph)" x2="$xx" y2="$(40+ph+4)" stroke="black"/>""")
            println(io, """<text x="$xx" y="$(40+ph+16)" text-anchor="middle">$(round(tv, digits=1))</text>""")
        end
        for yv in range(ymin, ymax; length = 3)
            yy = sy(yv)
            println(io, """<line x1="$(x0-4)" y1="$yy" x2="$x0" y2="$yy" stroke="black"/>""")
            println(io, """<text x="$(x0-6)" y="$(yy+4)" text-anchor="end">$(round(yv, digits=1))</text>""")
        end
        # ED curve
        pts = [(sx(t), sy(getr(U, CHIS[1], t).ed)) for t in ts]
        pd = join(["$(round(q[1],digits=1)),$(round(q[2],digits=1))" for q in pts], " ")
        println(io, """<polyline points="$pd" fill="none" stroke="black" stroke-width="2"/>""")
        for q in pts
            println(io, """<circle cx="$(round(q[1],digits=1))" cy="$(round(q[2],digits=1))" r="2.5" fill="black"/>""")
        end
        # TDVP curves
        for chi in CHIS
            pts = [(sx(t), sy(getr(U, chi, t).mps)) for t in ts]
            pd = join(["$(round(q[1],digits=1)),$(round(q[2],digits=1))" for q in pts], " ")
            println(io, """<polyline points="$pd" fill="none" stroke="$(colors[chi])" stroke-width="2" stroke-dasharray="5,4"/>""")
        end
    end
    # legend
    ly = 40 + ph + 30
    println(io, """<line x1="20" y1="$ly" x2="60" y2="$ly" stroke="black" stroke-width="2"/>""")
    println(io, """<text x="66" y="$(ly+4)">ED (exact)</text>""")
    for (i, chi) in enumerate(CHIS)
        lx = 150 + i * 130
        println(io, """<line x1="$lx" y1="$ly" x2="$(lx+40)" y2="$ly" stroke="$(colors[chi])" stroke-width="2" stroke-dasharray="5,4"/>""")
        println(io, """<text x="$(lx+46)" y="$(ly+4)">TDVP2 χ=$chi</text>""")
    end
    println(io, "</svg>")
    open(path, "w") do f
        write(f, String(take!(io)))
    end
end
