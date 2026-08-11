### Setting CEWH-approved colour palette for the Goulburn MER project


set_colours <- function(palette = "aqua", alpha = 1) {
  # Set the colours for the CEWH palette
  options(cewh_palette = list(
    col1 = rgb(8/255, 58/255, 66/255, alpha),   # Dark Aqua
    col2 = rgb(25/255, 124/255, 125/255, alpha),     # Mid Aqua
    col3 = rgb(40/255, 161/255, 151/255, alpha),   # Aqua
    col4 = rgb(154/255, 255/255, 190/255, alpha),    # Light Aqua
    col5 = rgb(40/255, 97/255, 64/255, alpha),    # PANTONE 7734 C (dark green)
    col6 = rgb(253/255, 183/255, 26/255, alpha),   # PANTONE 1235 C (yellow)
    col7 = rgb(134/255, 38/255, 51/255, alpha),   # PANTONE 202 C (dark red)
    col8 = rgb(108/255, 194/255, 74/255, alpha),    # PANTONE 360 C (green)
    col9 = rgb(167/255, 41/255, 41/255, alpha),     # PANTONE 7627 C (red)
    col10 = rgb(100/255, 100/255, 100/255, alpha)    # PANTONE 7417 C (grey)
  ))
  
  # put each col object into the environment
  for (i in 1:length(options()$cewh_palette)) {
    assign(paste0("col", i), options()$cewh_palette[[paste0("col", i)]], envir = .GlobalEnv)
  }
}

show_colours <- function() {
  cols <- options()$cewh_palette
  n <- length(cols)
  
  # Open an empty plot
  plot(1, type = "n", xlim = c(0.5, n + 0.5), ylim = c(0, 1),
       axes = FALSE, xlab = "", ylab = "", main = "CEWH Palette")
  
  # Draw coloured rectangles
  for (i in seq_len(n)) {
    rect(i - 0.4, 0, i + 0.4, 1, col = cols[[i]], border = NA)
    text(i, -0.1, labels = names(cols)[i], xpd = TRUE)
  }
}
