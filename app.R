library(shiny)

# Source helper modules
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)

source("ui.R")
source("server.R")

shinyApp(ui = ui, server = server)
