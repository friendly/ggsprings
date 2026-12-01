# Prettier springs: design notes

Notes from 2026-12-01, written after the spring-network snapshots and GIF. They are ideas for a later
session; nothing here is implemented.

## What looks weak now

In the network figures (`?simulate_network`, the "Animating Springs" article) the springs are thin
single-colour polylines.

- **Crossings are hard to read.** Where 40 springs cross in the middle of the network, the zigzags
  merge into a grey tangle, and you can't follow one spring through it.
- **Ends are unclear.** The coils start right at the centre of the point, so the spring seems to grow
  out of the dot instead of being attached to it.
- **They look flat.** A zigzag reads as a "spring" symbol, not as a spring. Nothing suggests a wire
  wound in 3D.
- **Short springs crowd.** A heavily compressed spring is a solid smudge. The same problem shows in
  Anscombe set IV (TASKS.md, section C).

Some of this is plain plotting style, not the spring. Draw the springs under the points, use
`geom_point(shape = 21, fill = "white")` for the nodes, and use `lineend = "round"`. The examples
should do these anyway.

## Where the drawing happens (constraints)

- `GeomSpring$draw_panel()` transforms only the endpoints. It builds a `springGrob` (a `gTree`) with
  per-spring `diameter` and `coils`, the layer param `shape`, and a `gpar`.
- `makeContent.springGrob()` converts the endpoints to mm and calls `spring_path()` for each spring.
  That returns the **centreline** of the wire as an `x, y` data frame. All the springs are then
  drawn as one `polylineGrob` (`id.lengths`), with per-spring `gp`, and zero-length springs are
  dropped.
- `spring_path()` makes the shape from a parameter `t` in [0, 1], an angle `theta` of 2πct (c is
  the number of coils), an envelope `env` that tapers the first and last half-coil, and a
  sideways offset `wiggle(theta)`. `"coil"` adds an extra term along the spring axis.
- `draw_key_spring()` and `create_spring()` (the data-unit path, for `geom_path()`) reuse
  `spring_path()`. Any new style has to work in all three places.

So the natural extension points are:

1. `spring_path()` returns more than the centreline: a `part` column (lead, coil, hook) and a
   `depth` column, for which side of a helix a point is on.
2. `makeContent.springGrob()` turns that into **several** grobs: an outline underneath, then the
   back strands, the front strands and the end pieces, each with its own `gp`.

## Ideas

### 1. Outline / halo (biggest gain, simplest)

Draw each spring twice: first a wider line in an outline colour (white for a halo, dark for a
cartoon look), then the spring itself on top. Crossing springs then separate visually, like roads
on a map. This only adds a second `polylineGrob` before the main one in `makeContent()`, with
`lwd = lwd + 2 * outline.linewidth`.

### 2. End leads, hooks and loops

Real springs have straight ends and hooks. Options:

- `lead`: a straight section at each end before the coils start, as a fraction of the length
  (`0.1`) or in mm. The coils fill `[lead, 1 - lead]` of `t`, using the same taper. This also keeps
  a compressed spring's coils away from the dots.
- `ends = "hook"` or `"loop"`: a small circle of about `diameter / 2` at each end, drawn around the
  attachment point, so the spring visibly hangs on the point.

```
  plain:     ●/\/\/\/\/\/●
  lead:      ●──/\/\/\/\──●
  loop:      ●○─/\/\/\/\─○●
```

### 3. A 3D `"helix"` shape

A helix seen from the side, with the back half of each turn behind the front half. Using the same
`theta`, the wire is in front where `cos(theta) > 0` and behind where it is < 0. Split the path at
those crossings and draw:

- the back strands first: lighter (`alpha` about 0.4, or a mix towards white), maybe thinner;
- then the front strands at full colour.

A full-colour front strand crossing over a faded back strand looks like a wound wire. Draw all the
back strands of all springs first, then all the front strands, so springs that cross also layer
sensibly. The along-axis term from `"coil"` (s > 0) could be reused, so that a compressed helix
shows true loops.

```
  zigzag:  /\/\/\/\        helix:  )))))))   (front strokes dark, back strokes faint)
```

### 4. Metallic / shaded wire

A simplified tube look: draw the spring three times, each thinner than the last, in a dark shade,
the base colour, then a light highlight. It looks good large, but is probably too much at 0.5 mm.
It is a preset more than a feature, and could be built from ideas 1 and 3.

### 5. Colour along the spring

For networks, colour each spring from the colour of one node to the other (`colour` → `colour2`),
like `ggforce::geom_link2()`. grid strokes cannot take gradients, as far as I know (to check: R ≥
4.1 supports gradient *fills*, and I'm not sure about strokes). So it would mean splitting each
spring into short segments with interpolated colours. That costs more and is more work; it may be
better left to users, via `create_spring()` and `geom_path()`.

### 6. Other mechanical symbols (new `shape` values)

For physics illustrations, the standard engineering symbols could join the "zigzag" family:

- `"dashpot"`: a damper (a piston in a cylinder). It fits the damping in `simulate_network()` and
  the regression-rod animation, and would allow a "spring + damper" figure.
- `"rubber"`: a straight line that gets thinner as it stretches (width ∝ 1/length). It is an
  honest picture of Hooke's law with no coils at all, and good for very crowded plots.

These are lower priority; mention them as possibilities only.

## API options

**A. More `shape` values.** For example `shape = "helix"`, `"helix3d"`, `"zigzag-lead"`. This is
simple, but it mixes two different things: the curve of the wire, and how it is drawn (outline,
ends, shading). The number of combinations would explode.

**B. More layer parameters on `geom_spring()`.** For example `ends =`, `lead =`, `outline.colour =`,
`outline.linewidth =`, `back.alpha =`. This follows ggplot2's own naming (`geom_label()` in 4.0 has
`border.colour`, `text.colour`), but it makes the `geom_spring()` signature long.

**C. A style object, like `arrow()` (recommended).** Keep `shape` for the curve of the wire (zigzag,
wave, coil, plus a new helix), and add one argument `style = spring_style(...)` for the rest:

```r
geom_spring(shape = "helix",
            style = spring_style(ends = "loop", lead = 0.1,
                                 outline = "white", outline.linewidth = 0.6,
                                 back.alpha = 0.35))
```

- `spring_style()` checks its arguments and returns a classed list, so it can be validated once,
  documented on one page, and passed down to `springGrob()`, `draw_key_spring()` and
  `create_spring()`.
- **Presets:** `spring_style("cartoon")`, `"metal"`, `"plain"` (the default, which gives exactly
  today's output). Named presets make it easy for users to get pretty springs, and the examples
  can use them.
- **Mostly params, not aesthetics.** Outline colour could be an aesthetic later, if there's a use.
  `diameter`, `coils` and `weight` stay as aesthetics. You can already map `diameter` to something
  (e.g. thinner when stretched); show that in an example rather than adding a feature.

## Implementation sketch

1. `spring_path()`: add arguments `lead = 0` and `ends = "none"`, and return the columns `part`
   and `depth` (`cos(theta)`, which is 0 for the flat shapes). With the defaults the `x, y` columns
   stay identical, so the existing tests keep passing.
2. `makeContent.springGrob()`: build a `gList`:
   - the outline polyline (if any);
   - the back polylines;
   - the front polylines;
   - the end loops (`circleGrob`, or polylines).

   Splitting a spring into front and back gives several runs per spring, so use `id` instead of
   `id.lengths`, and replicate the per-spring `gp` vectors (`col`, `lwd`, `lty`) to match the runs.
   The current "drop zero-length springs" indexing has to stay in sync.
3. `draw_key_spring()`: honour the style, so legends match.
4. `create_spring()`: return `part` and `depth` as well, so `geom_path()` users can style the
   pieces themselves.
5. Tests: unit tests on `spring_path()` (lead positions, loops closed, the front/back split points).
   Maybe vdiffr snapshots for a few styles; vdiffr is not used in the package yet.
6. Docs: a gallery figure in the README "Aesthetics and shapes" section, and in `?geom_spring`.
   Then redo the network snapshots and GIF with a preset.

## Vignette: "Drawing Springs" (planned)

When this work is done, it becomes a new vignette, "Drawing Springs". It should cover:

- the shapes (`"zigzag"`, `"wave"`, `"coil"`, `"helix"`);
- outlines in several colours (white, the background colour, and a contrasting colour such as red);
- thicker springs;
- the network example.

Use thick line widths (about 1.3–1.4) in its figures, so the styles are easy to tell apart.

## Order of work (suggested)

1. Outline/halo plus `lead`: small changes, and the most visible effect on the network plots.
2. `spring_style()` with presets, wired through the grob, the legend key and `create_spring()`.
3. `"helix"` with the front/back split.
4. Loops and hooks at the ends.
5. Maybe later: `"dashpot"`, `"rubber"`, colour along the spring.
