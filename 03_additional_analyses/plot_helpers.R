## Style and small functions shared by Fig 1K, Fig 1M and Fig 2F
COL_SEX <- c(Male = "#1169AB", Female = "#B92463")
COL_BAR <- "#D7D7D7"
PT  <- 10      # text size (pt)
LWD <- 0.35    # line width (mm)

stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "n.s.")))

## Sideways positions for dots: dots closer than `tol` in y are moved apart by `step`
spread_x <- function(y, tol, step) {
  x <- numeric(length(y)); placed <- integer(0)
  offsets <- c(0, as.vector(rbind(seq_len(8), -seq_len(8)))) * step
  for (i in order(y)) {
    near <- placed[abs(y[placed] - y[i]) < tol]
    x[i] <- offsets[!(round(offsets, 6) %in% round(x[near], 6))][1]
    placed <- c(placed, i)
  }
  x
}

theme_panel <- function() {
  theme_classic(base_size = PT) +
    theme(axis.line = element_line(linewidth = LWD, colour = "black"), axis.ticks = element_line(linewidth = LWD, colour = "black"),
          axis.ticks.x = element_blank(), axis.text = element_text(size = PT, colour = "black"),
          legend.title = element_blank())
}
