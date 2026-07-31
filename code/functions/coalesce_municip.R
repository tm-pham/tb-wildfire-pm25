# ============================================================================ #
# coalesce_municip(): municipality code for SINAN TB records
# ---------------------------------------------------------------------------- #
# The pipeline keys municipality-level case counts on ID_MUNIC_2, the patient's
# municipality of RESIDENCE. For Sao Paulo this field is unusable from 2013
# onward (coded 0 in 2013-2017, blank/NA from 2018) because SP notifies TB
# through its own state system (TBWeb), which does not populate ID_MUNIC_2.
# Using ID_MUNIC_2 alone therefore silently drops ~20% of national cases for
# half the study period (SP is 95% of all invalid-municipality records; see the
# project memory note "SP ID_MUNIC_2 gap").
#
# This helper coalesces ID_MUNIC_2 -> ID_MUNICIP, treating 0 as missing, so
# those records are retained.
#
# ##### IMPORTANT METHODOLOGICAL CAVEAT ######################################
# ID_MUNICIP is the municipality of NOTIFICATION, not of RESIDENCE. For every
# record that falls back, we are therefore NO LONGER using the patient's
# residential municipality for exposure assignment - we are using where the
# case was notified. The two fields disagree for ~16% of records where both are
# recorded (notification often happens at a referral facility in a different
# municipality). For SP from 2013 on, residence is simply unavailable, so
# notification is the only option; elsewhere the fallback is rare (<~1% of
# records). Any analysis that strictly requires municipality of residence should
# exclude the fallback records using municip_from_notification() below.
# ############################################################################
#
# coalesce_municip(residence, notification) -> numeric municipality code
#   (residence where valid, else notification). Logs how many records fell back.
# municip_from_notification(residence, notification) -> logical flag, TRUE when
#   the value came from ID_MUNICIP (i.e. is place of notification, not residence).

.clean_municip <- function(x) {
    v <- suppressWarnings(as.numeric(as.character(x)))
    v[v == 0] <- NA          # 0 is an invalid placeholder, not a municipality
    v
}

municip_from_notification <- function(residence, notification) {
    res   <- .clean_municip(residence)
    notif <- .clean_municip(notification)
    is.na(res) & !is.na(notif)
}

coalesce_municip <- function(residence, notification, verbose = TRUE) {
    res   <- .clean_municip(residence)
    notif <- .clean_municip(notification)
    fallback <- is.na(res) & !is.na(notif)
    code <- res
    code[fallback] <- notif[fallback]
    if (isTRUE(verbose) && any(fallback)) {
        n_fb  <- sum(fallback)
        n_tot <- sum(!is.na(code))
        message(sprintf(
            paste0("coalesce_municip(): %s of %s records (%.1f%%) use the ",
                   "NOTIFICATION municipality (ID_MUNICIP) because residence ",
                   "(ID_MUNIC_2) is missing/zero. These are place-of-notification, ",
                   "NOT residence (chiefly Sao Paulo 2013+)."),
            format(n_fb, big.mark = ","), format(n_tot, big.mark = ","),
            100 * n_fb / max(n_tot, 1)))
    }
    code
}
