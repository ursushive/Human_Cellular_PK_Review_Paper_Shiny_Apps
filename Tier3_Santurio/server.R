library(ggplot2)
library(shiny)
library(DT)
library(deSolve)


Fun_ODE <- function(t, y, pars) {
   with (as.list(c(y, pars)), {
      # Since R already has F and T, we use Fx and Tx.
      Fx <- Tx / (A + Tx)
      dCD <- -beta * CD - eta * Fx * CD
      dCT <- eta * Fx * CD + flag(t) * kappa * Fx * CT - zeta * CT - epsilon * (1.0 - Fx) * CT + theta * Fx * CM
      dCM <- epsilon * (1.0 - Fx) * CT - theta * Fx * CM - mu * CM
      dTx <- rho * Tx * (1.0 - (Tx + Tn) / K) - gamma * CT / (B + CT) * Tx
      dTn <- rho * Tn * (1.0 - (Tx + Tn) / K) - g0 * gamma * CT / (B + CT) * Tn
      activation <- gB * Fx * CT + gC * Ma / (c + Ma) * CT + gK * CT / (B + CT) * Tx
      dMa <- activation * Mi - dM * Ma
      dMi <- rM - activation * Mi - dM * Mi
      dIL <- sigma + alpha * Ma - delta * IL
      return(list(dy = c(dCD, dCT, dCM, dTx, dTn, dMa, dMi, dIL)))
   })
}


server <- function(input, output, session) {


  observeEvent(input$execute, {

      # Input Parameters
      Dose_day0 <- input$CD0
      epsilon <- input$epsilon
      gamma <- input$gamma
      kappa <- input$kappa
      mu <- input$mu
      theta <- input$theta
      zeta <- input$zeta
      rho <- input$rho
      B <- input$B
      A <- input$A
      eta <- input$eta
      beta <- input$beta
      g0 <- input$g0
      sigma <- input$sigma
      delta <- input$delta
      alpha <- input$alpha
      dM <- input$dM
      gB <- input$gB
      gK <- input$gK
      gC <- input$gC
      rM <- input$rM
      c <- input$c
      K <- input$K


      pars <- c(Dose_day0 = Dose_day0,
		epsilon = epislon, 
		gamma = gamma, 
		kappa = kappa, 
		mu = mu, 
		theta = theta, 
		zeta = zeta, 
		B = B, 
		A = A, 
		eta = eta, 
		beta = beta, 
		g0 = g0, 
		sigma = sigma, 
		delta = delta, 
		alpha = alpha, 
		dM = dM, 
		gB = gB, 
		gK = gK, 
		gC = gC, 
		rM = rM, 
		c = c, 
		K = K
	       )


      times <- seq(0, input$T_final, by = input$T_step)


      # Notice the initial conditions are set here.
      # Be sure to use equals here, not <-
      y <- c(
             CD = input$CD0,
             CT = 0.0,
             CM = 0.0,
             Tx = input$TumorP,
             Tn = input$TumorN,
             Ma = 0.0,
             Mi = input$M_inactivated,
             IL = input$IL6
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

