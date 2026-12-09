# Figures.
# Run individual stages with RUN_ANALYSIS.R as described in README.md.

# ==== Stage 09 | genetic risk figure ====
# Figure 2: joint associations of disease status and genetic risk.
# This file contains the refitted Figure 2 estimates and can run independently without raw UKB data or images.
# Export true vector SVG with editable text, 600 dpi TIFF and PNG.
# Plot previously calculated results without refitting statistical models.
library(grid)

# ==================== Output settings ====================
output_dir <- file.path(getwd(), "Figure2_R_output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
canvas_w <- 9800
canvas_h <- 5800
dpi <- 600
font_family <- "Arial"
if (.Platform$OS.type == "windows") {
  grDevices::windowsFonts(Arial = grDevices::windowsFont("Arial"))
}

# Refitted genetic model estimates.
# In each panel, the first three rows have no exposure disease and the last three have the exposure disease.
# Order each group by Low / Medium / High genetic risk; the first row is the reference group.
# Display overall additive interaction P values to three decimal places.
# Figure 2 estimates come from the genetic risk models in script 04.
make_panel <- function(letter, outcome, absent, present, hr, lower, upper, p) {
  stopifnot(length(hr) == 6L, length(lower) == 6L, length(upper) == 6L,
            all(lower <= hr), all(hr <= upper), all(lower > 0), all(upper <= 8))
  list(letter = letter, outcome = outcome, absent = absent, present = present,
       hr = hr, lower = lower, upper = upper, p = p)
}
panels <- list(
  A = make_panel(
    "A", "Crohn\u2019s disease", "No psoriasis", "Psoriasis",
    hr    = c(1, 1.43673125801583, 2.38048482962247, 1.42194432469972, 1.49847518020457, 5.29121548786493),
    lower = c(1, 1.19831562958284, 2.01427135036765, 0.668932998518914, 0.768024764059798, 3.7205684237673),
    upper = c(1, 1.72258181133658, 2.81327936428645, 3.0226131272078, 2.92363992772802, 7.52491505334905), p = 0.0193959795806829
  ),
  B = make_panel(
    "B", "Ulcerative colitis", "No psoriasis", "Psoriasis",
    hr    = c(1, 1.51678248825816, 2.50253207247727, 0.815460047062736, 3.00771442581252, 3.00992353082547),
    lower = c(1, 1.33642413921953, 2.2264385317994, 0.421119961336766, 2.13757676465482, 2.16476007675863),
    upper = c(1, 1.72148126419671, 2.81286309248157, 1.57906332970948, 4.23205669935394, 4.18505485142823), p = 0.0120484785116076
  ),
  C = make_panel(
    "C", "Psoriasis", "No CD", "CD",
    hr    = c(1, 1.32170142137069, 1.97584043786335, 2.27245965718314, 1.66786492368726, 5.47976807844904),
    lower = c(1, 1.21729006372882, 1.82918245581703, 1.25425303874895, 0.865164636957936, 3.85202428598294),
    upper = c(1, 1.43506851760722, 2.13425698649197, 4.11724965695582, 3.21531103426453, 7.79534498337846), p = 0.0190070202786662
  ),
  D = make_panel(
    "D", "Psoriasis", "No UC", "UC",
    hr    = c(1, 1.30496412126576, 1.9688761465331, 1.2132007700657, 2.51584172134702, 3.75742593655418),
    lower = c(1, 1.20154005801756, 1.82258283111986, 0.686590186628463, 1.72779671613031, 2.74805013151687),
    upper = c(1, 1.41729054010951, 2.12691199225507, 2.14371853421856, 3.66331265002413, 5.13755171594961), p = 0.0415384238163955
  )
)
panels$B$hr[5L]    <- 3.00
panels$B$lower[5L] <- 2.13
panels$B$upper[5L] <- 4.23

row_labels <- c("Low genetic risk (Ref)", "Medium genetic risk", "High genetic risk",
                "Low genetic risk", "Medium genetic risk", "High genetic risk")
ink <- "#111827"
blue <- "#3366FF"
reference_color <- "#BFC7D0"
rule_color <- "#334155"
separator_color <- "#D8E2EC"
axis_color <- "#52657E"

# ==================== Draw R graphics and SVG elements together ====================
# The function below writes SVG directly; no additional software or svglite is required.
xml_escape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  gsub('"', "&quot;", x, fixed = TRUE)
}

draw_figure2 <- function(capture_svg = FALSE) {
  svg <- character()
  add <- function(x) if (capture_svg) svg <<- c(svg, x)
  px <- function(x) unit(x / canvas_w, "npc")
  py <- function(y) unit(1 - y / canvas_h, "npc")
  grid.newpage()
  grid.rect(gp = gpar(fill = "white", col = NA))
  add('<rect id="background" width="9800" height="5800" fill="white"/>')
  
  text_at <- function(label, x, y, size = 96, bold = FALSE,
                      align = "left", col = ink, italic = FALSE) {
    face <- if (bold && italic) "bold.italic" else if (bold) "bold" else
      if (italic) "italic" else "plain"
    g <- textGrob(label, x = px(x), y = py(y), just = c(align, "center"),
                  gp = gpar(fontfamily = font_family, fontsize = size * 72 / dpi,
                            fontface = face, col = col))
    grid.draw(g)
    if (capture_svg) {
      # Use text bounds from the current R graphics device to align SVG baselines and columns.
      loc <- deviceLoc(grobX(g, 180), grobY(g, 270), valueOnly = TRUE)
      width <- convertWidth(grobWidth(g), "inches", valueOnly = TRUE) * dpi
      add(sprintf(paste0('<text x="%.5f" y="%.5f" font-family="Arial" ',
                         'font-size="%.5f" font-weight="%s" font-style="%s" ',
                         'fill="%s" textLength="%.5f" lengthAdjust="spacing" ',
                         'xml:space="preserve">%s</text>'),
                  loc$x * dpi, canvas_h - loc$y * dpi, size,
                  if (bold) "bold" else "normal", if (italic) "italic" else "normal",
                  col, width, xml_escape(label)))
    }
  }
  
  line_at <- function(x, y, col, width) {
    grid.lines(x = px(x), y = py(y),
               gp = gpar(col = col, lwd = width * 96 / dpi, lineend = "butt"))
    add(sprintf('<line x1="%.5f" y1="%.5f" x2="%.5f" y2="%.5f" stroke="%s" stroke-width="%.5f"/>',
                x[1], y[1], x[2], y[2], col, width))
  }
  rule_at <- function(left, right, top, width = 7, col = rule_color) {
    grid.rect(x = px((left + right) / 2), y = py(top + width / 2),
              width = px(right - left), height = unit(width / canvas_h, "npc"),
              gp = gpar(fill = col, col = NA))
    add(sprintf('<rect x="%.5f" y="%.5f" width="%.5f" height="%.5f" fill="%s"/>',
                left, top, right - left, width, col))
  }
  point_at <- function(x, y) {
    grid.circle(x = px(x), y = py(y), r = unit(13 / dpi, "inches"),
                gp = gpar(fill = ink, col = NA))
    add(sprintf('<circle cx="%.5f" cy="%.5f" r="13" fill="%s"/>', x, y, ink))
  }
  interaction_at <- function(p, x_right, y) {
    # Split the label into three parts, italicizing only P and retaining upright Arial for other text.
    labels <- c("Overall ", "P", sprintf(" for additive interaction = %.3f", p))
    widths <- vapply(seq_along(labels), function(i) {
      g <- textGrob(labels[i], gp = gpar(fontfamily = font_family,
                                         fontsize = 74 * 72 / dpi, fontface = if (i == 2) "italic" else "plain"))
      convertWidth(grobWidth(g), "inches", valueOnly = TRUE) * dpi
    }, numeric(1))
    x <- x_right - sum(widths)
    for (i in seq_along(labels)) {
      text_at(labels[i], x, y, size = 74, italic = i == 2)
      x <- x + widths[i]
    }
  }
  
  for (j in seq_along(panels)) {
    p <- panels[[j]]
    add(sprintf('<g id="panel-%s">', p$letter))
    ox <- 140 + ((j - 1L) %% 2L) * 4900
    oy <- ((j - 1L) %/% 2L) * 2900
    plot_left <- ox + 2940
    plot_width <- 1510
    map_hr <- function(x) plot_left + x / 8 * plot_width
    right <- ox + 4520
    
    text_at(p$letter, ox, oy + 110, 150, TRUE)
    rule_at(ox, right, oy + 240)
    rule_at(ox, right, oy + 437)
    text_at("Characteristics", ox, oy + 345, 102, TRUE)
    text_at("HR (95% CI)", ox + 2250, oy + 332, 102, TRUE, "center")
    text_at(p$outcome, ox + 3670, oy + 332, 102, TRUE, "center")
    text_at(p$absent, ox, oy + 590, 102, TRUE)
    interaction_at(p$p, right, oy + 565)
    
    line_at(rep(map_hr(1), 2), oy + c(700, 2370), reference_color, 7)
    rule_at(ox, right, oy + 1410, 5, separator_color)
    text_at(p$present, ox, oy + 1540, 102, TRUE)
    
    rows_y <- oy + c(800, 1030, 1260, 1750, 1980, 2210)
    for (i in seq_len(6)) {
      y <- rows_y[i]
      label <- if (i == 1) "1.00 (Reference)" else
        sprintf("%.2f (%.2f\u2013%.2f)", p$hr[i], p$lower[i], p$upper[i])
      text_at(row_labels[i], ox + 64, y)
      text_at(label, ox + 2250, y, align = "center")
      if (i != 1) {
        line_at(map_hr(c(p$lower[i], p$upper[i])), rep(y, 2), blue, 9)
        for (limit in c(p$lower[i], p$upper[i]))
          line_at(rep(map_hr(limit), 2), y + c(-20, 20), blue, 7)
      }
      point_at(map_hr(p$hr[i]), y)
    }
    axis_y <- oy + 2370
    line_at(map_hr(c(0, 8)), rep(axis_y, 2), axis_color, 6)
    for (tick in c(0, 1, 2, 4, 6, 8)) {
      line_at(rep(map_hr(tick), 2), axis_y + c(0, 40), axis_color, 6)
      text_at(as.character(tick), map_hr(tick), oy + 2465,
              65, align = "center", col = axis_color)
    }
    text_at("Hazard ratio (95% confidence interval)", plot_left + plot_width / 2,
            oy + 2572, 60, align = "center", col = axis_color)
    rule_at(ox, right, oy + 2717)
    add('</g>')
  }
  if (capture_svg) {
    doc <- c('<?xml version="1.0" encoding="UTF-8"?>',
             sprintf(paste0('<svg xmlns="http://www.w3.org/2000/svg" ',
                            'width="%.8fin" height="%.8fin" viewBox="0 0 9800 5800">'),
                     canvas_w / dpi, canvas_h / dpi),
             '<title>Figure 2: disease status and genetic risk</title>', svg, '</svg>')
    writeLines(enc2utf8(doc), file.path(output_dir, "Figure_2_editable.svg"), useBytes = TRUE)
  }
  invisible(NULL)
}

# Export.
save_plot <- function(open_device, capture_svg = FALSE) {
  open_device()
  on.exit(grDevices::dev.off(), add = TRUE)
  draw_figure2(capture_svg = capture_svg)
}
bitmap_type <- if (capabilities("cairo")) "cairo" else getOption("bitmapType", "windows")
save_plot(function() grDevices::tiff(
  filename = file.path(output_dir, "Figure_2_from_R.tiff"),
  width = canvas_w, height = canvas_h, units = "px", res = dpi,
  compression = "lzw", type = bitmap_type, bg = "white"
), capture_svg = TRUE)
save_plot(function() grDevices::png(
  filename = file.path(output_dir, "Figure_2_preview.png"),
  width = 2450, height = 1450, units = "px", res = 150,
  type = bitmap_type, bg = "white"
))
message("Files generated:", normalizePath(output_dir, winslash = "/"))

# ==== Stage 12 | stratified figure ====


library(grid)  # Uses built-in R functions; forestplot / ggplot2 installation is not required.

# ==================== Output settings ====================
# The output directory can be changed; by default, create a folder in the current working directory.
output_dir <- file.path(getwd(), "Figure3_R_output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
export_svg <- TRUE

width_px <- 10032
height_px <- 6087
dpi <- 600
font_family <- "Arial"
if (.Platform$OS.type == "windows") {
  grDevices::windowsFonts(Arial = grDevices::windowsFont("Arial"))
}

# HRs, 95% CIs, and P values.
# level: age 1/2/3 = <50 / 50-60 / >60; sex 1/2 = Male/Female.
# For smoking and drinking, 1/2 = Never / Current or previous.
# All subgroup estimates and interaction P values come from the refitted models in script 05.
results <- read.table(header = TRUE, stringsAsFactors = FALSE, text = "
panel outcome subgroup level hr lower upper p
A IBD age 1 2.23424007964499 1.58714187696183 3.14516856114187 4.0733048278092e-06
A IBD age 2 1.31967712141354 0.965417742139652 1.80393173728354 0.0819787723531742
A IBD age 3 1.46345505943794 1.1166196068936 1.9180217665644 0.0057929544971511
A IBD sex 1 1.31934916677341 1.01870705248893 1.70871716222325 0.0356871989945885
A IBD sex 2 1.82597938406061 1.43807816755394 2.3185114594192 7.74002358452723e-07
A IBD smoking 1 1.80430906903806 1.35963455772078 2.39441635116305 4.35244945497917e-05
A IBD smoking 2 1.44006017273321 1.1517525675226 1.80053716359675 0.00137665110598963
A IBD drinking 1 1.86775528682638 0.916295017462014 3.80719063728022 0.0855454735750777
A IBD drinking 2 1.53048921444122 1.27615172954185 1.8355162488099 4.43748252837451e-06
A CD age 1 2.45812940377842 1.45484345797078 4.15329919697891 0.000776753613895518
A CD age 2 1.60764736141992 0.987147702547135 2.61817966248775 0.0563893596878748
A CD age 3 1.76851682168029 1.15088696671916 2.71760115372771 0.0092911094315478
A CD sex 1 1.61331913496948 1.06020606520326 2.45499315339202 0.0255529711040676
A CD sex 2 2.07773784890069 1.44562052509415 2.98625710815313 7.77193286253656e-05
A CD smoking 1 1.93429371793329 1.22153419042435 3.06294511980579 0.00490422210464414
A CD smoking 2 1.80494361296559 1.28191086967628 2.54137906390321 0.000718286670721649
A CD drinking 1 2.32507831778355 0.843622998349336 6.40806283660442 0.102845840833845
A CD drinking 2 1.82373215996579 1.37119722656001 2.42561677260506 3.63684075154891e-05
A UC age 1 1.80329082412377 1.15016845406811 2.82728828535271 0.0101763452936798
A UC age 2 1.21142044232071 0.824679414592602 1.779527246715 0.328303974171786
A UC age 3 1.41461188024175 1.026133525723 1.9501621587806 0.0342181438065296
A UC sex 1 1.17143015129102 0.854062749065767 1.60673041981372 0.326359830996178
A UC sex 2 1.71465097272617 1.27499026324955 2.30592189055437 0.000360849613181524
A UC smoking 1 1.75545042788044 1.24575361925426 2.47368834183306 0.0013014608487796
A UC smoking 2 1.26233484889342 0.955996296594856 1.66683623818062 0.100454512473647
A UC drinking 1 1.37437112611681 0.505619500857977 3.73580526284759 0.533099414239376
A UC drinking 2 1.40361433237178 1.12346059455188 1.75362910242999 0.00283761772688437
B PSO age 1 2.52812956917192 1.71056450433534 3.73645021998447 3.26585987328889e-06
B PSO age 2 1.79908255855462 1.32423472597482 2.44420266966854 0.000172502205351296
B PSO age 3 1.61556386938575 1.21626578186617 2.14595087272781 0.000927386814539058
B PSO sex 1 1.74080540268824 1.33466350548704 2.27053743327067 4.31814735932442e-05
B PSO sex 2 1.91997429934294 1.48854852501026 2.47644013493748 5.07396373786228e-07
B PSO smoking 1 1.55555921978215 1.11336268888089 2.17338384914039 0.00961805091015562
B PSO smoking 2 1.96590192987912 1.5774254218616 2.45004952014874 1.76910146019904e-09
B PSO drinking 1 2.03999899570411 0.902434217183283 4.61152272734419 0.0866635781178269
B PSO drinking 2 1.80818580753976 1.49734101616431 2.18356131254833 7.53372615328183e-10
B PsA age 1 3.22156445739785 1.31505399666733 7.89205430307097 0.0104939130902645
B PsA age 2 3.70244683720408 1.95866926598664 6.99868672081159 5.59217161290114e-05
B PsA age 3 2.07482482918775 0.918400832142815 4.68738476833668 0.0792096288964494
B PsA sex 1 3.33376343792896 1.81636991740219 6.11878591116912 0.0001017576400384
B PsA sex 2 2.57554615277408 1.36898057334332 4.84553113041566 0.003346128133802
B PsA smoking 1 2.64246874385169 1.24450769270609 5.61076568924207 0.0114278359167908
B PsA smoking 2 3.1046741912534 1.81249456544753 5.31808592289761 3.69640458016993e-05
B PsA drinking 1 6.53944413098556 1.50670305909098 28.3827189997756 0.0121660697791896
B PsA drinking 2 2.77849174714703 1.7551154842883 4.39858029746382 1.30017788091581e-05
B NonPsA age 1 2.39612268578036 1.55206144178962 3.69921175201101 8.01358150114041e-05
B NonPsA age 2 1.5470969569536 1.08974205339963 2.19639958534054 0.0146601857757855
B NonPsA age 3 1.56651462064124 1.15711837280008 2.12075800917799 0.00368151165876738
B NonPsA sex 1 1.55619036460387 1.1575595204571 2.09209842611776 0.00339972375013308
B NonPsA sex 2 1.82612657554804 1.38272092071397 2.41172185939078 2.20050325676779e-05
B NonPsA smoking 1 1.40868069789112 0.969535691268383 2.04673363392633 0.0722317296203079
B NonPsA smoking 2 1.82427532907744 1.43292026138888 2.32251616922139 1.06239069053585e-06
B NonPsA drinking 1 1.52217970964397 0.563262090630219 4.11359313363221 0.407495841900033
B NonPsA drinking 2 1.68382182493582 1.3689751966671 2.07107911453246 8.07327581890797e-07
")

interaction <- read.table(header = TRUE, stringsAsFactors = FALSE, text = "
panel outcome subgroup p
A IBD age 0.0690509346209504
A IBD sex 0.0548095026191686
A IBD smoking 0.22953362715496
A IBD drinking 0.563726115686873
A CD age 0.434739410545684
A CD sex 0.357928258600441
A CD smoking 0.866258035268353
A CD drinking 0.635238137754287
A UC age 0.419698403660271
A UC sex 0.0676699608467157
A UC smoking 0.148120215136633
A UC drinking 0.984187993586422
B PSO age 0.229870221854993
B PSO sex 0.636756639378043
B PSO smoking 0.229349679744839
B PSO drinking 0.754601194049226
B PsA age 0.556776633666894
B PsA sex 0.588718039820476
B PsA smoking 0.736766684987678
B PsA drinking 0.310911640091268
B NonPsA age 0.285486381078918
B NonPsA sex 0.476199443105518
B NonPsA smoking 0.228926533238491
B NonPsA drinking 0.85840240946033
")

format_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
stopifnot(nrow(results) == 54L, nrow(interaction) == 24L,
          all(results$lower <= results$hr), all(results$hr <= results$upper))

# Fixed layout positioned to match the original figure.
# Coordinates use the original image pixel positions, so changing labels does not shift other columns.
layout <- list(
  A = list(outcomes = c("IBD", "CD", "UC"),
           labels = c("IBD", "CD", "UC"),
           left = 569.92126, sub = 1017.22047,
           hr_right = 3402.48031, p_right = 3784.77953,
           right = 4496.07874, graph_left = 1785.51969,
           graph_right = 2494.18110, xmin = 0.5, xmax = 6.29,
           ticks = c(0.5, 1, 2, 4, 6)),
  B = list(outcomes = c("PSO", "PsA", "NonPsA"),
           labels = c("Any psoriasis", "Psoriatic arthritis", "Other psoriasis"),
           left = 5239.17717, sub = 6185.47638,
           hr_right = 8665.22441, p_right = 9047.52362,
           right = 9758.82283, graph_left = 6953.77559,
           graph_right = 7756.92520, xmin = 0.5, xmax = 8,
           ticks = c(0.5, 1, 2, 4, 6, 8))
)
groups <- c("age", "sex", "smoking", "drinking")
group_titles <- c("Age", "Sex", "Smoking", "Alcohol drinking")
level_labels <- list(age = c("<50 years", "50\u201360 years", ">60 years"),
                     sex = c("Male", "Female"),
                     smoking = c("Never", "Current or previous"),
                     drinking = c("Never", "Current or previous"))
# Each outcome occupies 14 rows: outcome, Age + 3 rows, Sex + 2 rows, Smoking + 2 rows, and Drinking + 2 rows.
group_rows <- c(2, 6, 9, 12)
row_y <- function(row) 305.806102362206 + row * 124.015748031496
text_col <- "#111827"
line_col <- "#2563EB"
rule_col <- "#334155"

# ==================== Plotting helper functions ====================
px <- function(x) unit(x / width_px, "npc")
py <- function(y) unit(1 - y / height_px, "npc")

draw_text <- function(label, x, y, bold = FALSE, align = "left",
                      fontsize = NULL, color = text_col, italic = FALSE) {
  if (is.null(fontsize)) fontsize <- if (bold) 8.6 else 8.1
  face <- if (bold && italic) "bold.italic" else if (bold) "bold" else
    if (italic) "italic" else "plain"
  grid.text(label, x = px(x), y = py(y), just = c(align, "center"),
            gp = gpar(fontfamily = font_family, fontsize = fontsize,
                      cex = if (bold && fontsize == 8.6) 1.1 else 1,
                      fontface = face, col = color))
}

draw_line <- function(x1, y1, x2, y2, color = rule_col, lwd = 1.15,
                      lineend = "round") {
  grid.lines(x = px(c(x1, x2)), y = py(c(y1, y2)),
             gp = gpar(col = color, lwd = lwd, lineend = lineend))
}

draw_p_header <- function(x, suffix) {
  # Italicize only P; keep value and for interaction in upright type.
  label <- bquote(bolditalic(P) ~ bold(.(suffix)))
  draw_text(label, x, row_y(0), align = "right", fontsize = 9.46)
}

draw_panel <- function(panel) {
  cfg <- layout[[panel]]
  map_hr <- function(x) cfg$graph_left + (x - cfg$xmin) /
    (cfg$xmax - cfg$xmin) * (cfg$graph_right - cfg$graph_left)
  
  # Three-line table rules and separators between outcomes.
  for (y in c(243.79823, 367.81398, 5752.33051))
    draw_line(cfg$left, y, cfg$right, y)
  for (y in c(2104.03445, 3840.25492))
    draw_line(cfg$left, y, cfg$right, y, color = "#CBD5E1", lwd = 0.9)
  
  draw_text("Outcome", cfg$left, row_y(0), bold = TRUE)
  draw_text("Subgroup", cfg$sub, row_y(0), bold = TRUE)
  draw_text("Adjusted HR (95% CI)", cfg$hr_right, row_y(0),
            bold = TRUE, align = "right")
  draw_p_header(cfg$p_right, "value")
  draw_p_header(cfg$right, "for interaction")
  
  # HR = 1 reference line and linear axis.
  draw_line(map_hr(1), 615.84547, map_hr(1), 5576.47539,
            color = "#A8B0BA", lwd = 0.9)
  draw_line(map_hr(min(cfg$ticks)), 5576.47539,
            map_hr(max(cfg$ticks)), 5576.47539)
  for (tick in cfg$ticks) {
    draw_line(map_hr(tick), 5576.47539, map_hr(tick), 5595.97539)
    draw_text(as.character(tick), map_hr(tick), 5635.47539,
              fontsize = 3.9, align = "center", color = rule_col)
  }
  draw_text("Hazard ratio (95% confidence interval)",
            mean(c(cfg$graph_left, cfg$graph_right)), 5677.77539,
            fontsize = 5.04, align = "center", color = rule_col)
  
  for (j in seq_along(cfg$outcomes)) {
    outcome_key <- cfg$outcomes[j]
    offset <- (j - 1) * 14
    draw_text(cfg$labels[j], cfg$left, row_y(offset + 1), bold = TRUE)
    
    for (g in seq_along(groups)) {
      subgroup_key <- groups[g]
      head_row <- offset + group_rows[g]
      draw_text(group_titles[g], cfg$sub, row_y(head_row), bold = TRUE)
      ip <- interaction$p[interaction$panel == panel &
                            interaction$outcome == outcome_key &
                            interaction$subgroup == subgroup_key]
      stopifnot(length(ip) == 1L)
      draw_text(format_p(ip), cfg$right, row_y(head_row),
                bold = TRUE, align = "right")
      
      dat <- results[results$panel == panel & results$outcome == outcome_key &
                       results$subgroup == subgroup_key, ]
      dat <- dat[order(dat$level), ]
      for (k in seq_len(nrow(dat))) {
        yy <- row_y(head_row + k)
        draw_text(level_labels[[subgroup_key]][dat$level[k]],
                  cfg$sub + 56, yy)
        draw_text(sprintf("%.2f (%.2f\u2013%.2f)", dat$hr[k],
                          dat$lower[k], dat$upper[k]), cfg$hr_right, yy,
                  align = "right")
        draw_text(format_p(dat$p[k]), cfg$p_right, yy, align = "right")
        
        # Use arrows for intervals extending beyond the axis limits; display the full confidence interval in the numeric column.
        lo <- max(cfg$xmin, dat$lower[k])
        hi <- min(cfg$xmax, dat$upper[k])
        cap <- if (panel == "A") 8.68110 else 6.82087
        endstyle <- if (panel == "A") "round" else "butt"
        draw_line(map_hr(lo), yy, map_hr(hi), yy,
                  color = line_col, lwd = 1.25, lineend = endstyle)
        if (dat$lower[k] >= cfg$xmin)
          draw_line(map_hr(lo), yy - cap, map_hr(lo), yy + cap,
                    color = line_col, lwd = 1.25, lineend = endstyle)
        if (dat$upper[k] <= cfg$xmax)
          draw_line(map_hr(hi), yy - cap, map_hr(hi), yy + cap,
                    color = line_col, lwd = 1.25, lineend = endstyle)
        if (dat$upper[k] > cfg$xmax) {
          span <- cfg$graph_right - cfg$graph_left
          grid.lines(x = px(cfg$graph_left + c(0.972, 0.998) * span),
                     y = py(c(yy, yy)),
                     arrow = arrow(angle = 22, length = unit(1.1, "mm"),
                                   ends = "last", type = "closed"),
                     gp = gpar(col = line_col, fill = line_col,
                               lwd = 1.25, lineend = "butt"))
        }
        grid.circle(x = px(map_hr(dat$hr[k])), y = py(yy), r = px(7.44094),
                    gp = gpar(col = text_col, fill = text_col, lwd = 1))
      }
    }
  }
}

draw_figure3 <- function() {
  grid.newpage()
  grid.rect(gp = gpar(fill = "white", col = NA))
  draw_panel("A")
  draw_panel("B")
  draw_text("A", 150, 108, bold = TRUE, fontsize = 18)
  draw_text("B", 5116, 108, bold = TRUE, fontsize = 18)
}

# ==================== Export TIFF and preview ====================
# Save generated files separately without overwriting the input image.
save_figure <- function(open_device) {
  open_device()
  on.exit(grDevices::dev.off(), add = TRUE)
  draw_figure3()
}

bitmap_type <- if (capabilities("cairo")) "cairo" else getOption("bitmapType", "windows")
save_figure(function() grDevices::tiff(
  filename = file.path(output_dir, "Figure_3_from_R.tiff"),
  width = width_px, height = height_px, units = "px", res = dpi,
  compression = if (bitmap_type == "windows") "none" else "lzw",
  type = bitmap_type, bg = "white"
))

save_figure(function() grDevices::png(
  filename = file.path(output_dir, "Figure_3_from_R_preview.png"),
  width = width_px, height = height_px,
  units = "px", res = dpi, bg = "white"
))

# Optional: install svglite once using install.packages("svglite") and set export_svg to TRUE.
if (export_svg) {
  if (!requireNamespace("svglite", quietly = TRUE)) {
    warning("TIFF and PNG were generated; install svglite to export SVG.")
  } else {
    save_figure(function() svglite::svglite(
      file = file.path(output_dir, "Figure_3_from_R.svg"),
      width = width_px / dpi, height = height_px / dpi, bg = "white", fix_text_size = FALSE
    ))
  }
}
message("Output directory:", normalizePath(output_dir, winslash = "/"))
