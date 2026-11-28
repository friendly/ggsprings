# Least squares by springs: gapminder, Asia 2007
# Recreates the plot from Joshua Loftus' blog post "Least squares by springs"
# (man/figures/loftus-springs-ex1.png) using geom_residual_springs().
#
# geom_residual_springs() fits the same model as geom_smooth(), on the scale
# of the axes. With scale_x_log10(), that is lm(lifeExp ~ log10(gdpPercap)),
# so there is no need to fit the model and add fitted values to the data.

library(ggplot2)
library(ggsprings)

data(gapminder, package = "gapminder")
gm2007 <- subset(gapminder, year == 2007 & continent == "Asia")

# the line passes through the means of log10(x) and y
xbar <- 10^mean(log10(gm2007$gdpPercap))
ybar <- mean(gm2007$lifeExp)

ggplot(gm2007, aes(x = gdpPercap, y = lifeExp)) +
  geom_residual_springs(method = lm, formula = y ~ x,
                        colour = "darkgray", diameter = 2) +
  geom_smooth(method = lm, formula = y ~ x, se = FALSE) +
  geom_point(size = 2) +
  annotate("point", x = xbar, y = ybar, colour = "blue", size = 3) +
  scale_x_log10() +
  ylim(40, 85) +
  theme_minimal(base_size = 14)
