library(ggplot2)
library(shiny)
library(DT)
library(deSolve)


Fun_ODE <- function(t, y, pars) {
   with (as.list(c(y, pars)), {
      # If there are any equations of the form dy/dt = -ky, where k
      # is a constant number, then y = y0*exp(-k*t), 
      # where y0 = y(t = 0) [the initial condition].
      # One should code these values in directly.
      # E.g.
      n <- n0*exp(-k_decay*t)

      # Always have an equation on one single line, 
      # i.e. do not add carriage returns within equations.
      dy <- c*(y + z + n)
      dz <- d*(y*y - z + n)

      return(list(dy = c(dy, dz)))
   })
}


server <- function(input, output, session) {


  observeEvent(input$execute, {

      # Input Parameters
      c <- input$c
      d <- input$d
      n0 <- input$n0


      # Note in the below, we do not have to pass the variables in global.R.
      # Also, be sure to use equals here, not <-
      pars <- c(c = c,
		d = d, 
                n0 = n0
	       )


      times <- seq(0, input$T_final, by = input$T_step)


      # Notice the initial conditions are set here.
      # They must be in the same order as the equations.
      # Be sure to use equals here, not <-
      y <- c(
             y = input$y0,
             z = input$z0
	    )


      # rtol and atol = 1e-6 is the default accuracy in daspk.
      ODE <- daspk(y = y, times = times, func = Fun_ODE,
		          parms = pars, rtol = 1e-6, atol = 1e-6)

      output$plot <- renderPlot({
         plot(ODE, xlab = "time", ylab = "conc", type = c("l")) 
      })

      output$view <- DT::renderDataTable(ODE, rownames = FALSE)

     output$downloadData <- downloadHandler(
       filename = function() {
          fname <- "output"
          paste(fname, ".csv", sep = "")
       },
       content = function(file){
         write.table(ODE, file, row.names = F, quote = F, sep = ",")
       }
     )
})


}

