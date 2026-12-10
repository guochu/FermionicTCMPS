# Hand-rolled SVG plot (no matplotlib dependency): OSEE vs t per cut,
# Gaussian (solid) vs dm-route MPS (dashed), plus the deviation panel.
const COLORS = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd"]

function plot_profiles_svg(results, path)
    ts = sort(collect(unique(r.t for r in results)))
    ss = sort(collect(unique(r.s for r in results)))
    getr(t, s, f) = only(r[f] for r in results if r.t == t && r.s == s)

    W, H = 900, 420
    mL, mR, mT, mB = 60, 20, 30, 50
    pw, ph = W - mL - mR, (H - mT - mB - 20) ÷ 2
    panel2y = mT + ph + 40

    ymin = 0.0
    ymax = maximum(max(r.gaussian, r.mps) for r in results) * 1.15
    dmax = maximum(abs(r.delta) for r in results) * 1.2 + 1e-12

    sx(t) = mL + pw * (t - ts[1]) / (ts[end] - ts[1])
    sy1(y) = mT + ph * (1 - (y - ymin) / (ymax - ymin))
    sy2(d) = panel2y + ph * (1 - d / dmax)

    io = IOBuffer()
    println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="$W" height="$H" font-family="sans-serif" font-size="13">""")
    println(io, """<rect width="$W" height="$H" fill="white"/>""")
    println(io, """<text x="$(W/2)" y="20" text-anchor="middle" font-weight="bold">OSEE profiles: Gaussian (solid) vs dm-route MPS ×2 (dashed), Γ=0.1 K=3 β=10</text>""")

    # panel 1 frame + ticks
    println(io, """<line x1="$mL" y1="$(mT+ph)" x2="$(mL+pw)" y2="$(mT+ph)" stroke="black"/>""")
    println(io, """<line x1="$mL" y1="$mT" x2="$mL" y2="$(mT+ph)" stroke="black"/>""")
    for tv in range(ts[1], ts[end]; length = 5)
        x = sx(tv)
        println(io, """<line x1="$x" y1="$(mT+ph)" x2="$x" y2="$(mT+ph+4)" stroke="black"/>""")
        println(io, """<text x="$x" y="$(mT+ph+18)" text-anchor="middle">$(round(tv, digits=2))</text>""")
    end
    for yv in range(ymin, ymax; length = 4)
        y = sy1(yv)
        println(io, """<line x1="$(mL-4)" y1="$y" x2="$mL" y2="$y" stroke="black"/>""")
        println(io, """<text x="$(mL-6)" y="$(y+4)" text-anchor="end">$(round(yv, digits=2))</text>""")
    end
    println(io, """<text x="$(mL+pw/2)" y="$(H-8)" text-anchor="middle">t</text>""")
    println(io, """<text x="16" y="$(mT+ph/2)" text-anchor="middle" transform="rotate(-90 16 $(mT+ph/2))">OSEE</text>""")

    for (k, s) in enumerate(ss)
        color = COLORS[(k-1) % length(COLORS) + 1]
        pts_g = [(sx(t), sy1(getr(t, s, :gaussian))) for t in ts]
        pts_m = [(sx(t), sy1(getr(t, s, :mps))) for t in ts]
        pg = join(["$(round(p[1],digits=1)),$(round(p[2],digits=1))" for p in pts_g], " ")
        pm = join(["$(round(p[1],digits=1)),$(round(p[2],digits=1))" for p in pts_m], " ")
        println(io, """<polyline points="$pg" fill="none" stroke="$color" stroke-width="2"/>""")
        println(io, """<polyline points="$pm" fill="none" stroke="$color" stroke-width="2" stroke-dasharray="6,4"/>""")
        for p in pts_g
            println(io, """<circle cx="$(round(p[1],digits=1))" cy="$(round(p[2],digits=1))" r="3" fill="$color"/>""")
        end
        # legend inside panel
        ly = mT + 16 * k
        println(io, """<line x1="$(mL+10)" y1="$ly" x2="$(mL+50)" y2="$ly" stroke="$color" stroke-width="2"/>""")
        println(io, """<text x="$(mL+56)" y="$(ly+4)">cut s=$s (after site $(2s))</text>""")
    end

    # panel 2: deviation
    println(io, """<line x1="$mL" y1="$(panel2y+ph)" x2="$(mL+pw)" y2="$(panel2y+ph)" stroke="black"/>""")
    println(io, """<line x1="$mL" y1="$panel2y" x2="$mL" y2="$(panel2y+ph)" stroke="black"/>""")
    println(io, """<line x1="$mL" y1="$(sy2(0))" x2="$(mL+pw)" y2="$(sy2(0))" stroke="gray" stroke-dasharray="3,3"/>""")
    for yv in range(0, dmax; length = 3)
        y = sy2(yv)
        println(io, """<line x1="$(mL-4)" y1="$y" x2="$mL" y2="$y" stroke="black"/>""")
        println(io, """<text x="$(mL-6)" y="$(y+4)" text-anchor="end">$(round(yv, digits=3))</text>""")
    end
    println(io, """<text x="$(mL+pw/2)" y="$(panel2y+ph+18)" text-anchor="middle">t</text>""")
    println(io, """<text x="16" y="$(panel2y+ph/2)" text-anchor="middle" transform="rotate(-90 16 $(panel2y+ph/2))">Δ = MPS − 2×Gaussian</text>""")
    for (k, s) in enumerate(ss)
        color = COLORS[(k-1) % length(COLORS) + 1]
        pts = [(sx(t), sy2(getr(t, s, :delta))) for t in ts]
        pd = join(["$(round(p[1],digits=1)),$(round(p[2],digits=1))" for p in pts], " ")
        println(io, """<polyline points="$pd" fill="none" stroke="$color" stroke-width="2"/>""")
    end

    println(io, "</svg>")
    open(path, "w") do f
        write(f, String(take!(io)))
    end
end
