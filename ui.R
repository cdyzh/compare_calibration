library(shiny)

ui <- navbarPage(
  title  = "Calibration Comparison",
  id     = "nav",
  header = tags$head(
    tags$style(HTML("
      .shiny-plot-output { max-width: 1100px; }
      .btn-update  { margin-top: 6px; width: 100%; }
      .status-badge { margin-top: 8px; font-size: 0.92em; }
      .help-icon { color: #337ab7; padding: 0 0 0 4px;
                   vertical-align: middle; cursor: pointer; }

      /* ── Navbar tab group colours ─────────────────────────────────── */
      /* Data & Settings — indigo */
      .navbar-nav > li > a[data-value='Data & Settings'] {
        background-color: #5c6bc0; color: #fff !important; }
      .navbar-nav > li.active > a[data-value='Data & Settings'],
      .navbar-nav > li > a[data-value='Data & Settings']:hover,
      .navbar-nav > li > a[data-value='Data & Settings']:focus {
        background-color: #3949ab !important; color: #fff !important; }

      /* Method tabs — blue */
      .navbar-nav > li > a[data-value='KDE-LLR'],
      .navbar-nav > li > a[data-value='Brnich'],
      .navbar-nav > li > a[data-value='Zeiberg'],
      .navbar-nav > li > a[data-value='Pejaver'] {
        background-color: #1976d2; color: #fff !important; }
      .navbar-nav > li.active > a[data-value='KDE-LLR'],
      .navbar-nav > li.active > a[data-value='Brnich'],
      .navbar-nav > li.active > a[data-value='Zeiberg'],
      .navbar-nav > li.active > a[data-value='Pejaver'],
      .navbar-nav > li > a[data-value='KDE-LLR']:hover,
      .navbar-nav > li > a[data-value='Brnich']:hover,
      .navbar-nav > li > a[data-value='Zeiberg']:hover,
      .navbar-nav > li > a[data-value='Pejaver']:hover,
      .navbar-nav > li > a[data-value='KDE-LLR']:focus,
      .navbar-nav > li > a[data-value='Brnich']:focus,
      .navbar-nav > li > a[data-value='Zeiberg']:focus,
      .navbar-nav > li > a[data-value='Pejaver']:focus {
        background-color: #1565c0 !important; color: #fff !important; }

      /* Compare — orange */
      .navbar-nav > li > a[data-value='Compare'] {
        background-color: #e65100; color: #fff !important; }
      .navbar-nav > li.active > a[data-value='Compare'],
      .navbar-nav > li > a[data-value='Compare']:hover,
      .navbar-nav > li > a[data-value='Compare']:focus {
        background-color: #bf360c !important; color: #fff !important; }
    ")),
    tags$script(HTML("
      // Re-initialise popovers after each Shiny output update
      $(document).on('shiny:value', function() {
        setTimeout(function() {
          $('[data-toggle=\"popover\"]').popover({
            trigger: 'hover focus',
            html: true,
            container: 'body',
            placement: 'right'
          });
        }, 120);
      });
    "))
  ),

  # ── Data & Settings ────────────────────────────────────────────────────────
  tabPanel("Data & Settings",
    sidebarLayout(
      sidebarPanel(width = 3,

        tags$h4("Input data"),
        fileInput("file", "Upload CSV", accept = ".csv"),
        uiOutput("col_selectors"),

        tags$hr(),

        tags$h4("Score direction"),
        radioButtons("direction", NULL,
          choices  = c("Auto-detect"             = "auto",
                       "High score → pathogenic" = "high",
                       "Low score → pathogenic"  = "low"),
          selected = "auto"
        ),

        tags$hr(),

        tags$h4("Methods to run"),
        checkboxGroupInput("methods", NULL,
          choices  = c("KDE-LLR"               = "kde",
                       "Brnich (OddsPath)"     = "brnich",
                       "Zeiberg (skew-normal)" = "zeiberg",
                       "Pejaver (k-NN)"        = "pejaver"),
          selected = c("kde", "brnich", "zeiberg", "pejaver")
        ),

        tags$hr(),

        actionButton("run", "Run Analysis",
                     class = "btn-primary", style = "width:100%"),
        div(class = "status-badge", uiOutput("analysis_status"))
      ),

      mainPanel(width = 9,
        tags$h4("Data preview"),
        tableOutput("data_preview"),
        uiOutput("data_summary")
      )
    )
  ),

  # ── KDE-LLR ───────────────────────────────────────────────────────────────
  tabPanel("KDE-LLR",
    sidebarLayout(
      sidebarPanel(width = 3,
        tags$h4("KDE parameters"),
        selectInput("kde_kernel", "Kernel",
          choices  = c("gaussian", "epanechnikov", "rectangular",
                       "triangular", "biweight", "cosine", "optcosine"),
          selected = "gaussian"
        ),
        radioButtons("kde_bw_method", "Bandwidth method",
          choices  = c("Fixed (shared)"    = "fixed",
                       "Fixed (per-class)" = "fixed_sep",
                       "BCV (auto)"        = "bcv"),
          selected = "fixed"
        ),
        conditionalPanel(
          condition = "input.kde_bw_method === 'fixed'",
          numericInput("kde_bw", "Bandwidth value",
                       value = 0.1, min = 0.001, step = 0.01)
        ),
        conditionalPanel(
          condition = "input.kde_bw_method === 'fixed_sep'",
          numericInput("kde_bw_pos", "P/LP bandwidth",
                       value = 0.1, min = 0.001, step = 0.01),
          numericInput("kde_bw_neg", "B/LB bandwidth",
                       value = 0.1, min = 0.001, step = 0.01)
        ),
        conditionalPanel(
          condition = "input.kde_bw_method === 'bcv'",
          tags$details(
            tags$summary(tags$small("Advanced: search bounds (optional)")),
            numericInput("kde_bcv_lower", "Lower bound", value = NA),
            numericInput("kde_bcv_upper", "Upper bound", value = NA),
            tags$small(tags$em("Leave blank for data-driven defaults."))
          ),
          uiOutput("kde_bcv_bw_display")
        ),
        numericInput("kde_os", "Outlier suppression", value = 0.001, min = 0, step = 0.0005),
        tags$hr(),
        checkboxInput("kde_monotone", "Enforce monotonicity", value = FALSE),
        tags$hr(),
        actionButton("kde_update", "Update KDE-LLR",
                     class = "btn-info btn-update"),
        tags$hr(),
        tags$strong("Export plot"),
        tags$div(
          style = "display:flex; gap:6px; margin-top:6px;",
          downloadButton("kde_dl_svg", "SVG",
                         class = "btn-sm btn-default", style = "flex:1;"),
          downloadButton("kde_dl_pdf", "PDF + params",
                         class = "btn-sm btn-default", style = "flex:1;")
        )
      ),
      mainPanel(width = 9,
        uiOutput("kde_main")
      )
    )
  ),

  # ── Brnich ────────────────────────────────────────────────────────────────
  tabPanel("Brnich",
    sidebarLayout(
      sidebarPanel(width = 3,
        tags$h4("Brnich parameters"),
        radioButtons("brnich_thresh_mode", "Indeterminate zone boundaries",
          choices  = c("Use KDE threshold crossings" = "kde",
                       "Provide score thresholds"    = "custom"),
          selected = "kde"
        ),
        conditionalPanel(
          condition = "input.brnich_thresh_mode === 'custom'",
          numericInput("brnich_lower", "Lower boundary (score)", value = NA),
          numericInput("brnich_upper", "Upper boundary (score)", value = NA),
          tags$small(tags$em(
            "Variants outside the boundaries go to the benign or pathogenic side."
          ))
        ),
        tags$hr(),
        actionButton("brnich_update", "Update Brnich",
                     class = "btn-info btn-update"),
        tags$hr(),
        tags$strong("Export plot"),
        tags$div(
          style = "display:flex; gap:6px; margin-top:6px;",
          downloadButton("brnich_dl_svg", "SVG",
                         class = "btn-sm btn-default", style = "flex:1;"),
          downloadButton("brnich_dl_pdf", "PDF + params",
                         class = "btn-sm btn-default", style = "flex:1;")
        )
      ),
      mainPanel(width = 9,
        uiOutput("brnich_main")
      )
    )
  ),

  # ── Zeiberg ───────────────────────────────────────────────────────────────
  tabPanel("Zeiberg",
    sidebarLayout(
      sidebarPanel(width = 3,
        tags$h4("Zeiberg (skew-normal)"),
        tags$p(tags$em(
          "Fits a shared 2-component skew-normal mixture with per-class weight",
          "vectors (K=2 EM). No additional parameters required."
        )),
        tags$p(tags$em(
          "Select Zeiberg on the Data & Settings tab and click Run Analysis."
        )),
        tags$hr(),
        tags$strong("Export plot"),
        tags$div(
          style = "display:flex; gap:6px; margin-top:6px;",
          downloadButton("zeiberg_dl_svg", "SVG",
                         class = "btn-sm btn-default", style = "flex:1;"),
          downloadButton("zeiberg_dl_pdf", "PDF + params",
                         class = "btn-sm btn-default", style = "flex:1;")
        )
      ),
      mainPanel(width = 9,
        uiOutput("zeiberg_main")
      )
    )
  ),

  # ── Pejaver ───────────────────────────────────────────────────────────────
  tabPanel("Pejaver",
    sidebarLayout(
      sidebarPanel(width = 3,
        tags$h4("Pejaver (k-NN) parameters"),
        sliderInput("pejaver_k", "k — nearest neighbours",
          min = 10, max = 500, value = 100, step = 10),
        numericInput("pejaver_grid", "Grid points",
          value = 300, min = 50, max = 1000, step = 50),
        checkboxInput("pejaver_smooth", "Savitzky-Golay smoothing", value = TRUE),
        conditionalPanel(
          condition = "input.pejaver_smooth",
          sliderInput("pejaver_sw", "Window length (odd)",
            min = 3, max = 51, value = 11, step = 2),
          sliderInput("pejaver_so", "Polynomial order",
            min = 1, max = 5, value = 3, step = 1)
        ),
        tags$hr(),
        checkboxInput("pejaver_monotone", "Enforce monotonicity", value = FALSE),
        tags$hr(),
        actionButton("pejaver_update", "Update Pejaver k-NN",
                     class = "btn-info btn-update"),
        tags$hr(),
        tags$strong("Export plot"),
        tags$div(
          style = "display:flex; gap:6px; margin-top:6px;",
          downloadButton("pejaver_dl_svg", "SVG",
                         class = "btn-sm btn-default", style = "flex:1;"),
          downloadButton("pejaver_dl_pdf", "PDF + params",
                         class = "btn-sm btn-default", style = "flex:1;")
        )
      ),
      mainPanel(width = 9,
        uiOutput("pejaver_main")
      )
    )
  ),

  # ── Compare ───────────────────────────────────────────────────────────────
  tabPanel("Compare",
    fluidRow(column(12,
      uiOutput("compare_main")
    ))
  ),

  # ── Help ──────────────────────────────────────────────────────────────────
  tabPanel("Help",
    fluidRow(column(8, offset = 2,
      tags$h3("Input file format"),
      tags$p("Upload a ", tags$strong(".csv"), " file with at least two columns:"),
      tags$table(
        class = "table table-bordered",
        tags$thead(tags$tr(
          tags$th("Column"), tags$th("Type"), tags$th("Description")
        )),
        tags$tbody(
          tags$tr(
            tags$td(tags$strong("Score column")),
            tags$td("Numeric"),
            tags$td("Functional assay or computational prediction score for each variant.")
          ),
          tags$tr(
            tags$td(tags$strong("Label column")),
            tags$td("Character"),
            tags$td(HTML(
              'Must contain the substring <code>P/LP</code> for pathogenic/likely-pathogenic
               variants and <code>B/LB</code> for benign/likely-benign variants.
               Other rows (VUS etc.) are ignored during calibration but visible in density strips.
               Example: <code>"Variant_1 P/LP"</code>, <code>"gene_A B/LB"</code>.'
            ))
          )
        )
      ),

      tags$h3("Example CSV"),
      tags$p("First few rows of the BRCA1 example (extra columns like ",
             tags$code("gene_name"), " are ignored):"),
      tags$pre(
"score,label,gene_name
-0.045313469,B/LB,BRCA1
-0.973683313,VUS,BRCA1
-0.555503369,B/LB,BRCA1
0.168869883,VUS,BRCA1
-2.025644729,P/LP,BRCA1
-1.656569077,P/LP,BRCA1"
      ),
      downloadButton("download_example", "Download BRCA1 example CSV",
                     class = "btn-sm btn-default"),
      tags$br(), tags$br(),

      tags$h3("Workflow"),
      tags$ol(
        tags$li("Upload your CSV on the ", tags$strong("Data & Settings"), " tab; select score and label columns."),
        tags$li("Tick the methods you want in ", tags$strong("Methods to run"), "."),
        tags$li("Click ", tags$strong("Run Analysis"), " to run all selected methods."),
        tags$li("Navigate to each method tab to inspect plots and threshold tables."),
        tags$li("Adjust parameters on a method tab and click its ", tags$strong("Update"), " button to re-run only that method."),
        tags$li("Go to the ", tags$strong("Compare"), " tab for an overlay comparison.")
      ),

      tags$h3("Methods"),
      tags$dl(
        tags$dt("KDE-LLR"),
        tags$dd(HTML(
          "Kernel density estimation on P/LP and B/LB scores.
           log₁₀(LR) = log₁₀(KDEₚ / KDEᴮ).
           Uses the <code>maveLLR</code> package."
        )),
        tags$dt("Brnich (OddsPath)"),
        tags$dd(HTML(
          "3-region step function. Variants on the pathogenic side, indeterminate zone,
           and benign side. OddsPath = [P2 &times; (1&minus;P1)] / [(1&minus;P2) &times; P1].
           Boundaries from KDE crossings or user-supplied thresholds."
        )),
        tags$dt("Zeiberg (skew-normal)"),
        tags$dd(HTML(
          "Fits a shared 2-component skew-normal mixture (K=2 EM) with per-class weight
           vectors (via the <code>sn</code> package). LR⁺(x) = fₚ(x) / fᴮ(x)."
        )),
        tags$dt("Pejaver (k-NN)"),
        tags$dd(HTML(
          "Sliding-window LLR using k-nearest-neighbour windows.
           LR = (pos<sub>window</sub>/N<sub>pos</sub>) / (neg<sub>window</sub>/N<sub>neg</sub>).
           Optional Savitzky-Golay smoothing."
        ))
      ),

      tags$h3("Score direction"),
      tags$p(
        "\"Auto-detect\" infers direction from the KDE LLR curve sign.
         Override manually if the result is inverted."
      ),

      tags$h3("Required packages"),
      tags$p(HTML(
        "CRAN: <code>shiny</code>, <code>dplyr</code>, <code>ggplot2</code>,
         <code>patchwork</code>, <code>signal</code>, <code>sn</code>.<br>
         GitHub: <code>maveLLR</code> &mdash;
         install with <code>remotes::install_github(\"cdyzh/maveLLR\")</code>."
      ))
    ))
  )
)
