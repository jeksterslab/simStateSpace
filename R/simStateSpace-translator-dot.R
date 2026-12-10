.Translator <- function(model) {
  # The translator function of a model name (`x$model`).
  switch(
    EXPR = model,
    clpm = CLPM2SSM,
    riclpm = RICLPM2SSM,
    starts = STARTS2SSM,
    lcs = LCS2SSM,
    lcmsr = LCMSR2SSM,
    gclm = GCLM2SSM,
    ctpanel = CTPanel2SSM,
    stop(paste0("No translator for the model `", model, "`."))
  )
}
