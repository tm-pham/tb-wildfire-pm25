# ============================================================================ #
# coalesce_municip(): municipality code for SINAN TB records
# ---------------------------------------------------------------------------- #
# SINAN TB carries three municipality fields:
#   ID_MN_RESI  municipality of RESIDENCE at notification (field 18 of the
#               individual-notification form; NINDIN_DIC_DADOS.pdf p. 6)
#   ID_MUNIC_2  CURRENT municipality of residence (field 54 of the TB form;
#               TUBEN_DIC_DADOS.pdf). Auto-filled from field 18 at data entry
#               and updated when two records are linked (e.g. transfers).
#   ID_MUNICIP  municipality of NOTIFICATION (field 5; where the health unit is)
#
# The pipeline keys municipality-level case counts on ID_MN_RESI: residence at
# the time of notification is the closest to the exposure window before
# diagnosis. Where both are valid, ID_MN_RESI and ID_MUNIC_2 agree for 98.7% of
# records (2003-2023); disagreements are enriched for transfer outcomes, i.e.
# ID_MUNIC_2 records where the patient moved AFTER notification. ID_MN_RESI is
# also more complete: Sao Paulo leaves ID_MUNIC_2 empty from 2013 onward (coded
# 0 in 2013-2017, blank from 2018; SP notifies through its own TBWeb system),
# whereas ID_MN_RESI is >= 99.7% complete for SP in every year.
#
# Priority: ID_MN_RESI -> ID_MUNIC_2 -> ID_MUNICIP. 0 and state-only codes
# (XX0000, "municipality unknown") are treated as missing. Only ~0.25% of
# records fall back, nearly all of them to the notification municipality
# (ID_MUNIC_2 is rarely valid when ID_MN_RESI is not).
#
# coalesce_municip(residence, current_residence, notification)
#   -> numeric municipality code. Logs how many records fell back.
# municip_from_notification(residence, current_residence, notification)
#   -> logical flag, TRUE when the value came from ID_MUNICIP (i.e. is place of
#   notification, not residence).

.clean_municip <- function(x) {
    v <- suppressWarnings(as.numeric(as.character(x)))
    v[v %% 10000 == 0] <- NA  # 0 and XX0000 are placeholders, not municipalities
    v
}

municip_from_notification <- function(residence, current_residence, notification) {
    res   <- .clean_municip(residence)
    cur   <- .clean_municip(current_residence)
    notif <- .clean_municip(notification)
    is.na(res) & is.na(cur) & !is.na(notif)
}

coalesce_municip <- function(residence, current_residence, notification,
                             verbose = TRUE) {
    res   <- .clean_municip(residence)
    cur   <- .clean_municip(current_residence)
    notif <- .clean_municip(notification)
    from_cur   <- is.na(res) & !is.na(cur)
    from_notif <- is.na(res) & is.na(cur) & !is.na(notif)
    code <- res
    code[from_cur]   <- cur[from_cur]
    code[from_notif] <- notif[from_notif]
    if (isTRUE(verbose)) {
        n_tot <- sum(!is.na(code))
        message(sprintf(
            paste0("coalesce_municip(): of %s records with a municipality, %s ",
                   "(%.2f%%) use current residence (ID_MUNIC_2) and %s (%.2f%%) ",
                   "the NOTIFICATION municipality (ID_MUNICIP) because residence ",
                   "at notification (ID_MN_RESI) is missing/invalid; %s have none."),
            format(n_tot, big.mark = ","),
            format(sum(from_cur), big.mark = ","),
            100 * sum(from_cur) / max(n_tot, 1),
            format(sum(from_notif), big.mark = ","),
            100 * sum(from_notif) / max(n_tot, 1),
            format(sum(is.na(code)), big.mark = ",")))
    }
    code
}
