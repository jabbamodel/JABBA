# q1.prior is given on the scale of index/biomass, so changing the unit of catch
# (t or 1000 t) together with the prior must not change the stock status
library(JABBA)
data(iccat)
bet = iccat$bet

fit_unit = function(unit, q1.prior, q1.dist){
  catch = bet$catch
  catch[,2] = catch[,2]/unit
  jbinput = build_jabba(catch=catch,cpue=bet$cpue,se=bet$se,assessment="BET",scenario="q1prior",
                        model.type="Fox",q1.prior=q1.prior,q1.dist=q1.dist,verbose=FALSE)
  fit_jabba(jbinput,quickmcmc=TRUE,verbose=FALSE)
}

status = function(fit) fit$estimates[c("B_Bmsy.cur","H_Hmsy.cur"),"mu"]

# lognormal prior: mean and CV
t.ln  = fit_unit(1,    c(1e-6,0.2), "lnorm")
kt.ln = fit_unit(1000, c(1e-3,0.2), "lnorm")
stopifnot(all.equal(status(t.ln), status(kt.ln), tolerance=0.1))
stopifnot(all.equal(t.ln$estimates["MSY","mu"], 1000*kt.ln$estimates["MSY","mu"], tolerance=0.1))

# range prior: limits below the catchability without prior (about 9e-7), so q1 is pulled down in both units
t.rg  = fit_unit(1,    c(3e-7,5e-7), "range")
kt.rg = fit_unit(1000, c(3e-4,5e-4), "range")
stopifnot(t.rg$pars_posterior$q.1 >= 3e-7, t.rg$pars_posterior$q.1 <= 5e-7)
stopifnot(all.equal(status(t.rg), status(kt.rg), tolerance=0.1))

# a very narrow range must also start within its limits
nr = fit_unit(1, c(9.0e-7,9.2e-7), "range")
stopifnot(nr$pars_posterior$q.1 >= 9.0e-7, nr$pars_posterior$q.1 <= 9.2e-7)
