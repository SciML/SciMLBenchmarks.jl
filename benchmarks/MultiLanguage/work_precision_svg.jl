"""
    WorkPrecisionSVG(wp; title, colors, width = 800, height = 350)

Static SVG work-precision diagram of `wp.wps`. Each curve plots the error named by its
`error_estimate` against its solve times on log10 axes, with one entry of `colors` per
curve. Non-finite and nonpositive points break a curve.
"""
struct WorkPrecisionSVG
    svg::String
end

Base.show(io::IO, ::MIME"image/svg+xml", plot::WorkPrecisionSVG) = print(io, plot.svg)

const SVG_MARKERS = (
    "M-4,0a4,4 0 1,0 8,0a4,4 0 1,0 -8,0z",
    "M-4,-4H4V4H-4z",
    "M0,-5L5,0L0,5L-5,0z",
    "M0,-5L5,4H-5z",
    "M0,5L5,-4H-5z",
)

svg_escape(text) =
    replace(replace(replace(string(text), "&" => "&amp;"), "<" => "&lt;"), ">" => "&gt;")

function svg_text(io, x, y, text; anchor = "middle", size = 11, attributes = "")
    return println(
        io, """<text x="$x" y="$y" text-anchor="$anchor" font-size="$size" $attributes>""",
        text, "</text>"
    )
end

svg_power(exponent) =
"""10<tspan dy="-5" font-size="8">$(isinteger(exponent) ? Int(exponent) : exponent)</tspan>"""

# Outward-rounded log10 limits on multiples of `step`, at least one step wide.
function svg_log_limits(values, step)
    low, high = floor(minimum(values) / step) * step, ceil(maximum(values) / step) * step
    return low == high ? (low - step, high + step) : (low, high)
end

function WorkPrecisionSVG(wp; title, colors, width = 800, height = 350)
    length(colors) == length(wp.wps) ||
        throw(DimensionMismatch("$(length(colors)) colors for $(length(wp.wps)) curves"))
    valid(value) = isfinite(value) && value > 0
    curves = map(wp.wps) do curve
        errors = getproperty(curve.errors, curve.error_estimate)
        [
            valid(error) && valid(time) ? (log10(error), log10(time)) : nothing
                for (error, time) in zip(errors, curve.times)
        ]
    end
    points = [point for curve in curves for point in curve if point !== nothing]
    isempty(points) && throw(ArgumentError("no finite positive work-precision points"))

    left, right, top, bottom = 235, width - 20, 35, height - 50
    xlow, xhigh = svg_log_limits(first.(points), 1)
    ylow, yhigh = svg_log_limits(last.(points), 0.5)
    xpixel(x) = round(left + (x - xlow) / (xhigh - xlow) * (right - left); digits = 2)
    ypixel(y) = round(bottom - (y - ylow) / (yhigh - ylow) * (bottom - top); digits = 2)

    io = IOBuffer()
    println(
        io, """<svg xmlns="http://www.w3.org/2000/svg" width="$width" height="$height" """,
        """viewBox="0 0 $width $height" font-family="sans-serif">"""
    )
    println(io, """<rect width="$width" height="$height" fill="white"/>""")
    svg_text(io, (left + right) / 2, 22, svg_escape(title); size = 15)
    for x in xlow:xhigh
        println(io, """<path d="M$(xpixel(x)),$(top)V$bottom" stroke="#ddd"/>""")
        svg_text(io, xpixel(x), bottom + 18, svg_power(x))
    end
    for y in ylow:0.5:yhigh
        println(io, """<path d="M$left,$(ypixel(y))H$right" stroke="#ddd"/>""")
        svg_text(io, left - 6, ypixel(y) + 4, svg_power(y); anchor = "end")
    end
    println(
        io, """<rect x="$left" y="$top" width="$(right - left)" """,
        """height="$(bottom - top)" fill="none" stroke="black"/>"""
    )
    xlabel = svg_escape("Error ($(wp.error_estimate))")
    svg_text(io, (left + right) / 2, height - 12, xlabel; size = 13)
    ylabel_y = (top + bottom) / 2
    svg_text(
        io, 180, ylabel_y, "Time (s)";
        size = 13, attributes = """transform="rotate(-90 180 $ylabel_y)\""""
    )

    row = min(19, (bottom - top) / length(curves))
    for (i, (curve, points, color)) in enumerate(zip(wp.wps, curves, colors))
        marker = SVG_MARKERS[mod1(i, length(SVG_MARKERS))]
        draw_marker(x, y) = println(
            io, """<path class="marker" d="$marker" transform="translate($x,$y)" """,
            """fill="$color" stroke="black" stroke-width="0.7"/>"""
        )
        path = IOBuffer()
        connected = false
        for point in points
            if point !== nothing
                print(path, connected ? "L" : "M", xpixel(point[1]), ",", ypixel(point[2]))
            end
            connected = point !== nothing
        end
        label = svg_escape(curve.name)
        println(io, """<g class="series"><title>$label</title>""")
        println(
            io, """<path d="$(String(take!(path)))" fill="none" stroke="$color" """,
            """stroke-width="3" stroke-linejoin="round"/>"""
        )
        foreach(p -> p === nothing || draw_marker(xpixel(p[1]), ypixel(p[2])), points)
        println(io, "</g>")
        y = round(top + (i - 0.5) * row; digits = 2)
        println(io, """<path d="M8,$(y)H32" stroke="$color" stroke-width="3"/>""")
        draw_marker(20, y)
        svg_text(io, 38, y + 4, label; anchor = "start")
    end
    print(io, "</svg>")
    return WorkPrecisionSVG(String(take!(io)))
end
