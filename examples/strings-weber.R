# The Weber problem with geom_strings(): Varignon's frame
#
# Where should one warehouse go, to supply the 48 continental US states with the
# least total travel, weighted by population? Varignon's frame solves it: drill a
# hole in a table at each state, pass a string through each hole, tie them in a
# knot on top, and hang a weight proportional to the population from each string
# below. Each string pulls the knot towards its state with the same force at any
# distance, so the knot rests where the weighted sum of distances is smallest: the
# weighted spatial median (Fermat-Weber point).
#
# geom_strings() draws a string from the knot (x, y) through a ring at each state
# (xend, yend) to a hanging weight whose area is proportional to `weight`.

library(ggplot2)
library(ggsprings)

st <- data.frame(name = state.name, x = state.center$x, y = state.center$y,
                 pop = state.x77[, "Population"] / 1000)     # millions, 1975
st <- subset(st, !name %in% c("Alaska", "Hawaii"))

# Weiszfeld's algorithm: each string acts like a spring of stiffness m / d, so
# move to the weighted mean with weights m / d, and repeat
weber <- function(x, y, m = 1, iter = 500, tol = 1e-9) {
  m <- rep_len(m, length(x))
  v <- c(weighted.mean(x, m), weighted.mean(y, m))
  for (i in seq_len(iter)) {
    d <- pmax(sqrt((x - v[1])^2 + (y - v[2])^2), 1e-12)
    w <- m / d
    v_new <- c(sum(w * x), sum(w * y)) / sum(w)
    if (sum(abs(v_new - v)) < tol) break
    v <- v_new
  }
  setNames(v, c("x", "y"))
}

knot <- weber(st$x, st$y, st$pop)
centroid <- c(x = weighted.mean(st$x, st$pop), y = weighted.mean(st$y, st$pop))

ggplot(st, aes(x = knot["x"], y = knot["y"], xend = x, yend = y)) +
  annotation_borders("state", colour = "grey80", fill = "grey97") +
  geom_strings(aes(weight = pop), color = "grey35", fill = "#3366FF",
               linewidth = 0.3, ring.size = 1.6, tail.length = 1, mass.size = 1.6) +
  annotate("point", knot["x"], knot["y"], color = "red", size = 3) +
  annotate("point", centroid["x"], centroid["y"], color = "red", shape = 4, size = 3, stroke = 1.2) +
  annotate("text", knot["x"], knot["y"], label = "spatial median", color = "red",
           vjust = -1.1, fontface = "bold") +
  annotate("text", centroid["x"], centroid["y"], label = "centroid", color = "red",
           vjust = 2) +
  coord_quickmap() +
  labs(x = NULL, y = NULL,
       title = "Varignon's frame for the US: one warehouse for 48 states",
       subtitle = "Weights proportional to 1975 population; the knot rests at the weighted spatial median") +
  theme_void() +
  theme(plot.title = element_text(face = "bold"))

# Compare: equal weights. The knot moves to the unweighted spatial median.
knot1 <- weber(st$x, st$y)
ggplot(st, aes(x = knot1["x"], y = knot1["y"], xend = x, yend = y)) +
  annotation_borders("state", colour = "grey80", fill = "grey97") +
  geom_strings(color = "grey35", fill = "#3366FF", linewidth = 0.3,
               ring.size = 1.6, tail.length = 1, mass.size = 1.6) +
  annotate("point", knot1["x"], knot1["y"], color = "red", size = 3) +
  coord_quickmap() +
  labs(x = NULL, y = NULL, title = "Equal weights: the spatial median of the state centres") +
  theme_void()
