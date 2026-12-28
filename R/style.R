# ============================================================ #
# Tool:         style
# Description:  What each colour means in this package's charts, on top of the Flode chart style
# Flode Module: reach.basin
# Author:       Jonathan Payne
# Created:      2026-12-28
# Tier:         TBC
# Inputs:       Names of roles
# Outputs:      Colours
# Dependencies: reach.viz
# ============================================================ #

# The colours come from reach.viz, and no other file here holds one: a test checks that. These
# are functions, not constants, so a change there needs no rebuild here.

.colours <- function() {
  flood <- reach.viz::flood_colours()
  c(catchment = flood[["simulated"]], gauge = flood[["alternative"]], ink = flood[["ink"]])
}

.colour <- function(which) unname(.colours()[which])
