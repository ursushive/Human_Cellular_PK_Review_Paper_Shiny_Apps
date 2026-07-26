library(shiny)
library(DT)

# While not necessary, notice how the below numeric inputs are all in the same
# order as the input parameters in server.R. This is for easy of checking.
ui <- fluidPage(
  titlePanel("Cell Therapy Model"),
  sidebarLayout(
    sidebarPanel(
      numericInput("c", "c", value = 3.0e5),
      HTML('<hr />'),
      numericInput("d", "d", value = 2.0e5),
      HTML('<hr />'),
      numericInput("n0", "n0", value = 1.0e4),
      HTML('<hr />'),
      numericInput("y0", "y0", value = 1.0e2),
      HTML('<hr />'),
      numericInput("z0", "z0", value = 1.0e3),
      HTML('<hr />'),
      # Below is 5 days * 24 hours in 1 day.
      numericInput("T_final", "T_final", value = 5.0*24),
      # Below is time step in hours by which to output results.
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
