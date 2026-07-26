library(ggplot2)
library(shiny)
library(DT)
library(deSolve)


Fun_ODE <- function(t, y, pars) {
   with (as.list(c(y, pars)), {
      # Below log is natural log.
      dN <- -rN * N * log((N + C) / KN)
      # ncT and rCT are both temporary variables.
      ncT <- N + C   # Here, we would like to call it T, but that
                     # variable name is already taken in R.
      rCT <- rho_C + b * (ncT - KN)^2 / (a * ncT^2 + (ncT - KN)^2)
      dC <- -rCT * C * log((N + C) / KC)
      dB <- rB * B - gammaB * B * kB * C / (1.0 + kB * C) 

      return(list(dy = c(dN, dC, dB)))
   })
}


server <- function(input, output, session) {


  observeEvent(input$execute, {

      # Input Parameters
      rN <- input$rN
      rho_C <- input$rho_C
      rB <- input$rB
      gammaB <- input$gammaB
      a <- input$a
      b <- input$b
      kB <- input$kB

      # Note in the below, we do not have to pass the variables in global.R.
      pars <- c(rN = rN,
		rho_C = rho_C,
		rB = rB,
                gammaB = gammaB,
                a = a,
                b = b,
                kB = kB
	       )


      times <- seq(0, input$T_final, by = input$T_step)


      # Notice the initial conditions are set here.
      y <- c(
             N = input$N0,
             C = input$C0,
             B = input$B0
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

