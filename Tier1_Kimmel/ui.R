library(shiny)
library(DT)

# While not necessary, notice how the below numeric inputs are all in the same
# order as the input parameters in server.R. This is for easy of checking.
ui <- fluidPage(
  titlePanel("Cell Therapy Model"),
  sidebarLayout(
    sidebarPanel(
      numericInput("rN", "rN (day^-1)", value = 0.170),
      HTML('<hr />'),
      numericInput("rho_C", "rho_C (day^-1)", value = 0.0251),
      HTML('<hr />'),
      numericInput("rB", "rB (day^-1)", value = 0.065),
      HTML('<hr />'),
      numericInput("gammaB", "gammaB (day^-1)", value = 1.15),
      HTML('<hr />'),
      numericInput("a", "a", value = 0.423),
      HTML('<hr />'),
      numericInput("b", "b (day^-1)", value = 0.525),
      HTML('<hr />'),
      numericInput("kB", "kB (cells)", value = 2.024e9),
      HTML('<hr />'),
      numericInput("N0", "N(t = 0) (cells)", value = 3.0e9),
      HTML('<hr />'),
      numericInput("C0", "C(t = 0) (cells)", value = 1.8e8),
      HTML('<hr />'),
      numericInput("B0", "B(t = 0) (cells)", value = 9.484e10),
      HTML('<hr />'),
      # Below is number of days
      numericInput("T_final", "T_final", value = 180.0),
      # Below is time step by which to output results.
      numericInput("T_step", "T_step", value = 1.0),
      HTML('<hr />'),
      actionButton("execute", "Execute"),
      HTML('<hr />'),
      downloadButton("downloadData", "Download"),
      HTML('<hr />')
    ),
    mainPanel(
      plotOutput("plot", height = "1500px"),
      HTML('<br /><hr /><br />'),
      DT::dataTableOutput("view"),
    )
  )
)
