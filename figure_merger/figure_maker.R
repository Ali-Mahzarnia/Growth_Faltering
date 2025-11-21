# assemble_figure_final.R
suppressPackageStartupMessages({
  library(magick)
  library(grid)
})

# ------------------------- USER SETTINGS ---------------------------------------
FILES <- c("ABC.png","D.png","E.png","F.png","G.png","H.png","I.png","J.png")
ROWS <- 4
coln_in_rows <- c(1, 3,2, 2)   # row1: ABC | row2: D,E,F | row3: G | row4: H | row5: I | row6: J
scale <- c(1, 0.3, 0.3, 0.3, 0.5, 0.5, 0.5, 0.5)

TARGET_CELL_WIDTH <- "auto"  # "auto" or a positive number
TIGHT_PACK_ROWS <- c(2,3,4)      # row 2 is tight (D,E,F)
TIGHT_GUTTER_X  <- 0
GUTTER_X <- 20
GUTTER_Y <- 0

# Label rendering
LABEL_SIZE     <- 30
LABEL_COLOR    <- "black"
LABEL_FAMILY   <- "Arial"
LABEL_FACE     <- "bold"
LABEL_OFFSET_X <- 2
LABEL_OFFSET_Y <- 0

OUT_PNG <- "3.png"
OUT_PDF <- sub("\\.png$", ".pdf", OUT_PNG)

# ------------------ Helper: render label via ragg ------------------------------
render_label_png <- function(text, size_px = 70, color = "black",
                             family = "Arial", face = "bold", padding_px = 4) {
  if (!requireNamespace("ragg", quietly = TRUE)) {
    stop("Package 'ragg' is required. install.packages('ragg')")
  }
  W <- max(4*size_px, 400L); H <- max(2*size_px, 200L)
  tf <- tempfile(fileext = ".png")
  ragg::agg_png(filename = tf, width = W, height = H,
                background = "transparent", res = 72)
  grid::grid.newpage()
  grid::grid.text(label = text, x = 0, y = 1, just = c("left","top"),
                  gp = grid::gpar(
                    col = color, fontsize = size_px, fontfamily = family,
                    fontface = switch(tolower(face),
                                      "bold"=2,"italic"=3,"bold.italic"=4,1)))
  dev.off()
  lab <- image_read(tf) |> image_trim()
  if (padding_px > 0) {
    lab <- image_border(lab, color = "transparent",
                        geometry = sprintf("%dx%d", padding_px, padding_px))
  }
  lab
}

# ----------------------------- LOAD PANELS -------------------------------------
if (!length(FILES)) stop("FILES is empty.")
if (sum(coln_in_rows) != length(FILES)) {
  stop("Layout mismatch: sum(coln_in_rows) = ", sum(coln_in_rows),
       " vs length(FILES) = ", length(FILES))
}
if (length(scale) != length(FILES)) {
  stop("scale length must equal length(FILES).")
}

imgs <- lapply(FILES, image_read)
info <- do.call(rbind, lapply(imgs, function(im){
  ii <- image_info(im); c(w = ii$width, h = ii$height)
}))
w <- as.numeric(info[, "w"]); h <- as.numeric(info[, "h"])

# Map to rows/cols
row_vec <- integer(); col_vec <- integer(); k <- 1
for (r in seq_len(ROWS)) for (c in seq_len(coln_in_rows[r])) {
  row_vec[k] <- r; col_vec[k] <- c; k <- k + 1
}

layout <- data.frame(
  file = FILES, row = row_vec, col = col_vec,
  w = w, h = h, scale = scale, stringsAsFactors = FALSE
)

# ------------------------ HARD-CODED LABELS ------------------------------------
# ABC.png unlabeled; D,E,F -> A,B,C; G,H,I,J -> D,E,F,G
labels_by_file <- c(
  "ABC.png" = "",
  "D.png"   = "D",
  "E.png"   = "E",
  "F.png"   = "F",
  "G.png"   = "G",
  "H.png"   = "H",
  "I.png"   = "I",
  "J.png"   = "J"
)
layout$label <- unname(labels_by_file[layout$file])

# ----------------- TARGET WIDTH (non-tight rows) -------------------------------
if (identical(TARGET_CELL_WIDTH, "auto")) {
  target_w <- min(layout$w)
} else if (is.numeric(TARGET_CELL_WIDTH) && TARGET_CELL_WIDTH > 0) {
  target_w <- TARGET_CELL_WIDTH
} else stop("TARGET_CELL_WIDTH must be 'auto' or a positive number.")

# ---------------------------- RESIZE -------------------------------------------
row_w_base <- rep(target_w, ROWS)
layout$new_w <- pmin(row_w_base[layout$row] * layout$scale, layout$w)
layout$new_h <- layout$h * (layout$new_w / layout$w)

layout$cell_w <- ifelse(layout$row %in% TIGHT_PACK_ROWS,
                        layout$new_w, row_w_base[layout$row])

row_h <- sapply(split(layout$new_h, layout$row), max)

# --------------------------- CANVAS SIZE ---------------------------------------
row_indices <- split(seq_len(nrow(layout)), layout$row)
row_cols    <- sapply(split(layout$col, layout$row), length)

row_total_width <- numeric(ROWS)
for (r in seq_len(ROWS)) {
  idx <- row_indices[[r]]
  row_gx <- if (r %in% TIGHT_PACK_ROWS) TIGHT_GUTTER_X else GUTTER_X
  row_total_width[r] <- sum(layout$cell_w[idx]) + (row_cols[r] - 1) * row_gx
}

canvas_w <- max(row_total_width)
canvas_h <- sum(row_h) + (ROWS - 1) * GUTTER_Y + ceiling(LABEL_SIZE * 1.5)
canvas <- image_blank(canvas_w, canvas_h, color = "white")

# -------------------------- PRE-RENDER LABELS ----------------------------------
label_imgs <- lapply(layout$label, function(txt) {
  if (nzchar(txt)) render_label_png(txt, size_px = LABEL_SIZE, color = LABEL_COLOR,
                                    family = LABEL_FAMILY, face = LABEL_FACE, padding_px = 4)
  else NULL
})

# ------------------------------- COMPOSE ---------------------------------------
y_cursor <- 0
for (r in seq_len(ROWS)) {
  idx <- row_indices[[r]]
  row_gx <- if (r %in% TIGHT_PACK_ROWS) TIGHT_GUTTER_X else GUTTER_X
  x_start <- (canvas_w - row_total_width[r]) / 2
  x_cursor <- x_start
  
  for (i in idx) {
    im <- imgs[[i]]
    nw <- layout$new_w[i]; nh <- layout$new_h[i]
    
    if (nw < layout$w[i] || nh < layout$h[i]) {
      im <- image_resize(im,
                         geometry_size_pixels(width = nw, height = nh),
                         filter = "Lanczos")
    }
    
    dx <- (layout$cell_w[i] - nw) / 2
    dy <- (row_h[r] - nh) / 2
    
    canvas <- image_composite(
      canvas, im,
      offset = paste0("+", round(x_cursor + dx), "+", round(y_cursor + dy))
    )
    
    if (!is.null(label_imgs[[i]])) {
      label_x <- round(x_cursor + dx + LABEL_OFFSET_X)
      label_y <- round(y_cursor + dy + LABEL_OFFSET_Y)
      canvas <- image_composite(
        canvas, label_imgs[[i]],
        offset = paste0("+", label_x, "+", label_y)
      )
    }
    
    x_cursor <- x_cursor + layout$cell_w[i] + row_gx
  }
  
  y_cursor <- y_cursor + row_h[r] + GUTTER_Y
}

# -------------------------------- SAVE -----------------------------------------
image_write(canvas, OUT_PNG, density = 600)
image_write(canvas, OUT_PDF, format = "pdf", density = 600)
cat("✅ Saved:", OUT_PNG, "and", OUT_PDF, "\n")
