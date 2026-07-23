library(shiny)
library(dplyr)
library(ggplot2)
library(patchwork)
library(maveLLR)
library(signal)
library(sn)

server <- function(input, output, session) {

  # ── Raw CSV ────────────────────────────────────────────────────────────────
  raw_df <- reactive({
    req(input$file)
    tryCatch(
      read.csv(input$file$datapath, stringsAsFactors = FALSE),
      error = function(e) {
        showNotification(paste("CSV read error:", e$message), type = "error")
        NULL
      }
    )
  })

  output$col_selectors <- renderUI({
    req(raw_df())
    cols <- names(raw_df())

    .help_btn <- function(id, content) {
      tags$button(
        id = id, type = "button",
        class = "btn btn-xs btn-link help-icon",
        `data-toggle`    = "popover",
        `data-placement` = "right",
        `data-trigger`   = "hover focus",
        `data-html`      = "true",
        `data-content`   = content,
        tags$span(class = "glyphicon glyphicon-question-sign")
      )
    }

    tagList(
      tags$div(
        style = "display:flex; align-items:center; margin-bottom:2px;",
        tags$label("Score column", style = "margin:0; font-weight:600;"),
        .help_btn("score_help",
          "Must be a <strong>numeric</strong> column. Non-numeric values are ignored.")
      ),
      selectInput("score_col", NULL, choices = cols,
                  selected = if ("score" %in% cols) "score" else cols[1]),

      tags$div(
        style = "display:flex; align-items:center; margin-bottom:2px;",
        tags$label("Label column", style = "margin:0; font-weight:600;"),
        .help_btn("label_help",
          paste0(
            "Must contain <strong>P/LP</strong> (pathogenic / likely-pathogenic)",
            " and <strong>B/LB</strong> (benign / likely-benign).<br>",
            "Other rows are treated as VUS and excluded from calibration."
          ))
      ),
      selectInput("label_col", NULL, choices = cols,
                  selected = if ("sample_name" %in% cols) "sample_name"
                             else cols[min(2L, length(cols))])
    )
  })

  output$data_preview <- renderTable({
    req(raw_df())
    head(raw_df(), 6L)
  }, striped = TRUE, bordered = TRUE, hover = TRUE)

  output$data_summary <- renderUI({
    req(raw_df(), input$score_col, input$label_col)
    df    <- raw_df()
    score <- suppressWarnings(as.numeric(df[[input$score_col]]))
    lbl   <- df[[input$label_col]]
    n_pos <- sum(grepl("P/LP", lbl, fixed = TRUE))
    n_neg <- sum(grepl("B/LB", lbl, fixed = TRUE))
    tags$p(tags$strong(sprintf(
      "%d rows | %d P/LP | %d B/LB | score range [%.3f, %.3f]",
      nrow(df), n_pos, n_neg,
      min(score, na.rm = TRUE), max(score, na.rm = TRUE)
    )))
  })

  output$download_example <- downloadHandler(
    filename = "BRCA1_example_input.csv",
    content  = function(file) {
      file.copy("BRCA1_example_input.csv", file)
    }
  )

  # ── Application state ──────────────────────────────────────────────────────
  rv <- reactiveValues(
    # Shared parsed state
    parsed             = NULL,
    x_range            = NULL,
    score_col          = NULL,
    high_is_pathogenic = NULL,
    methods            = character(0),
    run_status         = "idle",   # "idle" | "running" | "done" | "error"
    # Per-method results
    kde_obj            = NULL,
    kde_llr_fun        = NULL,
    kde_curve          = NULL,
    kde_crossings      = NULL,
    kde_intervals      = NULL,
    kde_bw_used        = NULL,
    brnich_result      = NULL,
    zeiberg_result     = NULL,
    pejaver_curve      = NULL
  )

  # ── Helpers ────────────────────────────────────────────────────────────────

  .parse_data <- function() {
    parsed <- tryCatch(
      parse_input(raw_df(), input$score_col, input$label_col),
      error = function(e) {
        showNotification(paste("Data error:", e$message), type = "error"); NULL
      }
    )
    if (is.null(parsed)) return(FALSE)
    if (length(parsed$pos) < 5L) {
      showNotification("Need at least 5 P/LP variants.", type = "error"); return(FALSE)
    }
    if (length(parsed$neg) < 5L) {
      showNotification("Need at least 5 B/LB variants.", type = "error"); return(FALSE)
    }
    rv$parsed    <- parsed
    rv$x_range   <- parsed$x_range
    rv$score_col <- input$score_col
    TRUE
  }

  .update_direction <- function() {
    rv$high_is_pathogenic <- switch(input$direction,
      "high" = TRUE,
      "low"  = FALSE,
      "auto" = {
        if (!is.null(rv$kde_obj)) {
          infer_direction(rv$kde_obj$llr, rv$x_range)
        } else if (!is.null(rv$parsed)) {
          p    <- rv$parsed
          ybin <- c(rep(1L, length(p$pos)), rep(0L, length(p$neg)))
          isTRUE(suppressWarnings(
            cor(c(p$pos, p$neg), ybin, use = "complete.obs")) > 0)
        } else {
          TRUE
        }
      }
    )
  }

  .run_kde <- function() {
    p <- rv$parsed
    if (is.null(p)) return()

    method <- input$kde_bw_method

    bw     <- NULL
    bw_pos <- NULL
    bw_neg <- NULL

    if (method == "bcv") {
      all_scores <- c(p$pos, p$neg)
      lo   <- suppressWarnings(as.numeric(input$kde_bcv_lower))
      hi   <- suppressWarnings(as.numeric(input$kde_bcv_upper))
      args <- list(x = all_scores)
      if (is.finite(lo)) args$lower <- lo
      if (is.finite(hi)) args$upper <- hi
      bw <- tryCatch(
        do.call(bw.bcv, args),
        error = function(e) {
          showNotification(
            paste("BCV failed, falling back to Silverman's rule:", e$message),
            type = "warning"
          )
          bw.nrd0(all_scores)
        }
      )
    } else if (method == "fixed_sep") {
      bw_pos <- input$kde_bw_pos
      bw_neg <- input$kde_bw_neg
    } else {
      bw <- input$kde_bw
    }

    rv$kde_bw_used <- if (method == "fixed_sep")
      c(pos = bw_pos, neg = bw_neg) else bw

    obj <- tryCatch(
      build_kde(p$pos, p$neg,
                bw                  = bw,
                bw_pos              = bw_pos,
                bw_neg              = bw_neg,
                kernel              = input$kde_kernel,
                outlier_suppression = input$kde_os),
      error = function(e) {
        showNotification(paste("KDE error:", e$message), type = "error"); NULL
      }
    )
    rv$kde_obj <- obj

    if (!is.null(obj)) {
      curve <- kde_curve_df(obj, rv$x_range)
      if (isTRUE(input$kde_monotone)) curve <- monotonise_llr(curve)
      rv$kde_curve <- curve

      llr_fun <- if (isTRUE(input$kde_monotone))
        approxfun(curve$score, curve$log10lr, rule = 2)
      else
        obj$llr

      rv$kde_llr_fun   <- llr_fun
      rv$kde_crossings <- find_llr_crossings(llr_fun, LLR_THRESHOLDS, rv$x_range)
      rv$kde_intervals <- if (!is.null(rv$kde_crossings))
        llr_intervals_from_fun(llr_fun, rv$kde_crossings, rv$x_range) else NULL
    } else {
      rv$kde_llr_fun   <- NULL
      rv$kde_curve     <- NULL
      rv$kde_crossings <- NULL
      rv$kde_intervals <- NULL
    }
    .update_direction()
  }

  .run_brnich <- function() {
    p <- rv$parsed
    if (is.null(p)) return()
    .update_direction()
    bounds <- tryCatch({
      if (input$brnich_thresh_mode == "kde") {
        if (is.null(rv$kde_intervals)) {
          showNotification(
            "Brnich uses KDE thresholds but KDE has not been run. Run KDE first or use custom thresholds.",
            type = "warning"
          )
          return()
        }
        brnich_bounds_from_kde(rv$kde_intervals, rv$x_range)
      } else {
        lo <- as.numeric(input$brnich_lower)
        hi <- as.numeric(input$brnich_upper)
        if (!is.finite(lo) || !is.finite(hi)) {
          showNotification("Brnich: provide valid lower and upper score thresholds.", type = "error")
          return()
        }
        list(ind_left = min(lo, hi), ind_right = max(lo, hi))
      }
    }, error = function(e) {
      showNotification(paste("Brnich bounds error:", e$message), type = "error"); NULL
    })
    if (is.null(bounds)) return()
    rv$brnich_result <- tryCatch(
      build_brnich(p$df_ref, rv$score_col, ".label",
                   rv$x_range, rv$high_is_pathogenic,
                   bounds$ind_left, bounds$ind_right),
      error = function(e) {
        showNotification(paste("Brnich error:", e$message), type = "error"); NULL
      }
    )
  }

  .run_zeiberg <- function() {
    p <- rv$parsed
    if (is.null(p)) return()
    rv$zeiberg_result <- tryCatch(
      build_zeiberg(p$pos, p$neg),
      error = function(e) {
        showNotification(paste("Zeiberg error:", e$message), type = "error"); NULL
      }
    )
  }

  .run_pejaver <- function() {
    p <- rv$parsed
    if (is.null(p)) return()
    curve <- tryCatch(
      pejaver_knn_llr(p$pos, p$neg,
                      k          = input$pejaver_k,
                      n_grid     = input$pejaver_grid,
                      smooth_win = if (isTRUE(input$pejaver_smooth)) input$pejaver_sw else 0L,
                      smooth_ord = input$pejaver_so),
      error = function(e) {
        showNotification(paste("Pejaver error:", e$message), type = "error"); NULL
      }
    )
    if (!is.null(curve) && isTRUE(input$pejaver_monotone))
      curve <- monotonise_llr(curve)
    rv$pejaver_curve <- curve
  }

  # ── Run Analysis (all selected methods) ───────────────────────────────────
  observeEvent(input$run, {
    req(raw_df(), input$score_col, input$label_col, input$methods)
    rv$run_status <- "running"

    withProgress(message = "Running analysis…", value = 0, {

      incProgress(0.05, detail = "Parsing data")
      ok <- .parse_data()
      if (!ok) { rv$run_status <- "error"; return() }

      rv$methods <- input$methods

      # Clear results for methods no longer selected
      if (!"kde"     %in% input$methods) {
        rv$kde_obj <- NULL; rv$kde_curve <- NULL
        rv$kde_crossings <- NULL; rv$kde_intervals <- NULL
      }
      if (!"brnich"  %in% input$methods) rv$brnich_result  <- NULL
      if (!"zeiberg" %in% input$methods) rv$zeiberg_result <- NULL
      if (!"pejaver" %in% input$methods) rv$pejaver_curve  <- NULL

      if ("kde" %in% input$methods) {
        incProgress(0.15, detail = "Building KDE-LLR")
        .run_kde()
      } else {
        .update_direction()
      }

      if ("brnich" %in% input$methods) {
        incProgress(0.10, detail = "Building Brnich")
        .run_brnich()
      }

      if ("zeiberg" %in% input$methods) {
        incProgress(0.10, detail = "Fitting Zeiberg skew-normal mixture")
        .run_zeiberg()
      }

      if ("pejaver" %in% input$methods) {
        incProgress(0.50, detail = "Computing Pejaver k-NN")
        .run_pejaver()
      }

      incProgress(0.10, detail = "Done")
    })

    rv$run_status <- "done"
  })

  # ── Per-method update buttons ──────────────────────────────────────────────
  observeEvent(input$kde_update, {
    if (is.null(rv$parsed)) {
      showNotification("Click Run Analysis first to load data.", type = "warning"); return()
    }
    withProgress(message = "Updating KDE-LLR…", { .run_kde() })
  })

  observeEvent(input$brnich_update, {
    if (is.null(rv$parsed)) {
      showNotification("Click Run Analysis first to load data.", type = "warning"); return()
    }
    withProgress(message = "Updating Brnich…", { .run_brnich() })
  })

  observeEvent(input$pejaver_update, {
    if (is.null(rv$parsed)) {
      showNotification("Click Run Analysis first to load data.", type = "warning"); return()
    }
    withProgress(message = "Updating Pejaver k-NN…", { .run_pejaver() })
  })

  # ── Status badge (Data & Settings tab) ───────────────────────────────────
  output$analysis_status <- renderUI({
    switch(rv$run_status,
      idle    = NULL,
      running = tags$p(style = "color:#5bc0de; margin-top:8px;",
                       tags$strong("Running…")),
      done    = tags$p(style = "color:#5cb85c; margin-top:8px;",
                       tags$strong(sprintf("✓ %d method(s) complete.",
                                           length(rv$methods)))),
      error   = tags$p(style = "color:#d9534f; margin-top:8px;",
                       tags$strong("Analysis failed — see notifications."))
    )
  })

  output$kde_bcv_bw_display <- renderUI({
    req(rv$kde_bw_used, input$kde_bw_method == "bcv")
    bw <- rv$kde_bw_used
    tags$p(style = "margin-top:6px; color:#555;",
           tags$strong("Selected h: "),
           if (length(bw) == 2)
             sprintf("P/LP %.4f | B/LB %.4f", bw["pos"], bw["neg"])
           else
             sprintf("%.4f", bw))
  })

  # ── KDE tab ────────────────────────────────────────────────────────────────
  output$kde_main <- renderUI({
    if (rv$run_status == "idle")
      return(tags$p(tags$em("Upload data, select KDE-LLR in Methods, and click Run Analysis.")))
    if (!"kde" %in% rv$methods)
      return(tags$p(tags$em("KDE-LLR was not selected. Tick it on the Data & Settings tab and re-run.")))
    if (is.null(rv$kde_obj))
      return(tags$p(class = "text-danger", "KDE-LLR failed — check notifications."))
    tagList(
      plotOutput("kde_plot", height = "480px"),
      tags$hr(),
      tags$h4("Threshold crossings"),
      tableOutput("kde_crossings")
    )
  })

  output$kde_plot <- renderPlot({
    req(rv$kde_obj, rv$kde_llr_fun)
    p <- rv$parsed
    maveLLR::drawDensityLLR_fixedRange(
      c(p$pos, p$neg),
      rv$kde_llr_fun,
      rv$kde_obj$posDens,
      rv$kde_obj$negDens,
      p$pos, p$neg
    )
  })

  output$kde_crossings <- renderTable({
    req(rv$kde_crossings)
    label_map <- c(
      "-1.27" = "BS (strong)",     "-0.32" = "BS (supporting)",
       "0.32" = "PS (supporting)",  "0.64" = "PS (moderate)",
       "1.27" = "PS (strong)",      "2.54" = "PVS"
    )
    out <- rv$kde_crossings[!is.na(rv$kde_crossings$crossing_score), ]
    if (nrow(out) == 0L)
      return(data.frame(Evidence = character(),
                        `LLR threshold`   = numeric(),
                        `Score threshold` = numeric(),
                        check.names = FALSE))
    out$Evidence          <- label_map[as.character(out$llr_threshold)]
    out$`LLR threshold`   <- out$llr_threshold
    out$`Score threshold` <- round(out$crossing_score, 4L)
    out[, c("Evidence", "LLR threshold", "Score threshold")]
  }, striped = TRUE, bordered = TRUE, hover = TRUE)

  # ── Brnich tab ─────────────────────────────────────────────────────────────
  output$brnich_main <- renderUI({
    if (rv$run_status == "idle")
      return(tags$p(tags$em("Upload data, select Brnich in Methods, and click Run Analysis.")))
    if (!"brnich" %in% rv$methods)
      return(tags$p(tags$em("Brnich was not selected. Tick it on the Data & Settings tab and re-run.")))
    if (is.null(rv$brnich_result))
      return(tags$p(class = "text-danger", "Brnich failed — check notifications."))
    plotOutput("brnich_plot", height = "480px")
  })

  output$brnich_plot <- renderPlot({
    req(rv$brnich_result)
    make_overlay_plot(
      curves_list        = list(),
      brnich_step        = rv$brnich_result$step_xy,
      brnich_vlines      = c(rv$brnich_result$diag$ind_left,
                              rv$brnich_result$diag$ind_right),
      df_ref             = rv$parsed$df_ref,
      score_col          = rv$score_col,
      x_range            = rv$x_range,
      high_is_pathogenic = rv$high_is_pathogenic
    )
  })

  # ── Zeiberg tab ────────────────────────────────────────────────────────────
  output$zeiberg_main <- renderUI({
    if (rv$run_status == "idle")
      return(tags$p(tags$em("Upload data, select Zeiberg in Methods, and click Run Analysis.")))
    if (!"zeiberg" %in% rv$methods)
      return(tags$p(tags$em("Zeiberg was not selected. Tick it on the Data & Settings tab and re-run.")))
    if (is.null(rv$zeiberg_result))
      return(tags$p(class = "text-danger", "Zeiberg failed — check notifications."))
    tagList(
      plotOutput("zeiberg_triplot", height = "620px"),
      tags$hr(),
      tags$h4("Threshold crossings"),
      tableOutput("zeiberg_crossings")
    )
  })

  output$zeiberg_triplot <- renderPlot({
    req(rv$zeiberg_result)
    make_zeiberg_triplot(rv$zeiberg_result, rv$parsed$df_ref, rv$score_col)
  }, height = 620)

  output$zeiberg_crossings <- renderTable({
    req(rv$zeiberg_result)
    ct <- zeiberg_crossings_table(rv$zeiberg_result)
    if (is.null(ct) || nrow(ct) == 0L)
      return(data.frame(Evidence = character(),
                        `LLR threshold`   = numeric(),
                        `Score threshold` = numeric(),
                        check.names = FALSE))
    names(ct) <- c("Evidence", "LLR threshold", "Score threshold")
    ct
  }, striped = TRUE, bordered = TRUE, hover = TRUE)

  # ── Pejaver tab ────────────────────────────────────────────────────────────
  output$pejaver_main <- renderUI({
    if (rv$run_status == "idle")
      return(tags$p(tags$em("Upload data, select Pejaver in Methods, and click Run Analysis.")))
    if (!"pejaver" %in% rv$methods)
      return(tags$p(tags$em("Pejaver was not selected. Tick it on the Data & Settings tab and re-run.")))
    if (is.null(rv$pejaver_curve))
      return(tags$p(class = "text-danger", "Pejaver failed — check notifications."))
    plotOutput("pejaver_plot", height = "480px")
  })

  output$pejaver_plot <- renderPlot({
    req(rv$pejaver_curve)
    make_overlay_plot(
      curves_list        = list(pejaver = rv$pejaver_curve),
      brnich_step        = NULL,
      brnich_vlines      = NULL,
      df_ref             = rv$parsed$df_ref,
      score_col          = rv$score_col,
      x_range            = rv$x_range,
      high_is_pathogenic = rv$high_is_pathogenic
    )
  })

  # ── Compare tab ────────────────────────────────────────────────────────────
  output$compare_main <- renderUI({
    if (rv$run_status == "idle")
      return(tags$p(tags$em("Upload data and click Run Analysis on the Data & Settings tab.")))
    tagList(
      tags$h4("Overlay odds plot"),
      plotOutput("overlay_plot", height = "500px"),
      tags$hr(),
      tags$h4("Evidence barplot"),
      plotOutput("barplot", height = "320px")
    )
  })

  output$overlay_plot <- renderPlot({
    req(rv$run_status != "idle")

    curves <- list()
    if (!is.null(rv$kde_curve))    curves[["kde"]]     <- rv$kde_curve
    if (!is.null(rv$pejaver_curve)) curves[["pejaver"]] <- rv$pejaver_curve
    if (!is.null(rv$zeiberg_result))
      curves[["zeiberg"]] <- rv$zeiberg_result$curve_df[, c("score", "log10lr", "method")]

    brnich_step   <- if (!is.null(rv$brnich_result)) rv$brnich_result$step_xy   else NULL
    brnich_vlines <- if (!is.null(rv$brnich_result))
      c(rv$brnich_result$diag$ind_left, rv$brnich_result$diag$ind_right) else NULL

    shiny::validate(shiny::need(
      length(curves) > 0 || !is.null(brnich_step),
      "No method results to display."
    ))

    make_overlay_plot(
      curves_list        = curves,
      brnich_step        = brnich_step,
      brnich_vlines      = brnich_vlines,
      df_ref             = rv$parsed$df_ref,
      score_col          = rv$score_col,
      x_range            = rv$x_range,
      high_is_pathogenic = rv$high_is_pathogenic
    )
  })

  output$barplot <- renderPlot({
    req(rv$run_status != "idle", !is.null(rv$x_range))

    xr <- rv$x_range

    # Clip interval edges to x_range for all methods so strips align exactly
    .clip <- function(df) {
      if (is.null(df) || nrow(df) == 0L) return(NULL)
      df$xmin <- pmax(df$xmin, xr[1])
      df$xmax <- pmin(df$xmax, xr[2])
      df[df$xmin < df$xmax, , drop = FALSE]
    }

    strips <- list()

    if (!is.null(rv$kde_intervals)) {
      ci <- .clip(rv$kde_intervals)
      if (!is.null(ci)) strips[["KDE-LLR"]] <- ci
    }

    if (!is.null(rv$brnich_result)) {
      ci <- .clip(rv$brnich_result$intervals)
      if (!is.null(ci)) strips[["Brnich (OddsPath)"]] <- ci
    }

    if (!is.null(rv$zeiberg_result)) {
      # Use full padded curve so curve_to_intervals starts outside x_range;
      # .clip() then trims edges to exactly xr[1]/xr[2] rather than the
      # nearest grid point, which would leave a small gap.
      zi <- curve_to_intervals(
        rv$zeiberg_result$curve_df[, c("score", "log10lr", "method")]
      )
      zi <- .clip(zi)
      if (!is.null(zi)) strips[["Zeiberg (skew-normal)"]] <- zi
    }

    if (!is.null(rv$pejaver_curve)) {
      pi <- curve_to_intervals(rv$pejaver_curve)
      pi <- .clip(pi)
      if (!is.null(pi)) strips[["Pejaver (k-NN)"]] <- pi
    }

    shiny::validate(shiny::need(length(strips) > 0, "No method results to display."))

    make_barplot(
      strips_list        = strips,
      kde_curve_df       = NULL,
      x_range            = xr,
      score_col          = rv$score_col,
      high_is_pathogenic = rv$high_is_pathogenic
    )
  })
}
