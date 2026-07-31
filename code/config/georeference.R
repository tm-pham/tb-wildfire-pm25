# ============================================================================ #
# Brazilian state and geobr reference constants
# ============================================================================ #

code_states <- c(
    12, 13, 14, 11, 15, 16, 17,
    21, 22, 23, 24, 25, 26, 27, 28, 29,
    51, 50, 52, 53,
    31, 32, 33, 35,
    41, 42, 43
)

abbrev_states <- c(
    "AC", "AM", "RR", "RO", "PA", "AP", "TO",
    "MA", "PI", "CE", "RN", "PB", "PE", "AL", "SE", "BA",
    "MT", "MS", "GO", "DF",
    "MG", "ES", "RJ", "SP",
    "PR", "SC", "RS"
)

name_states <- c(
    "Acre", "Amazonas", "Roraima", "Rondonia", "Para", "Amapa", "Tocantins",
    "Maranhao", "Piaui", "Ceara", "Rio Grande do Norte", "Paraiba",
    "Pernambuco", "Alagoas", "Sergipe", "Bahia",
    "Mato Grosso", "Mato Grosso do Sul", "Goias", "Distrito Federal",
    "Minas Gerais", "Espirito Santo", "Rio de Janeiro", "Sao Paulo",
    "Parana", "Santa Catarina", "Rio Grande do Sul"
)

state_table <- data.frame(
    code_state = code_states,
    abbrev_state = abbrev_states,
    name_state = name_states
)

GEOBR_RELEASE_BASE <-
    "https://github.com/ipeaGIT/geobr/releases/download/v1.7.0"

GEOBR_STATE_CODES <- c(
    11, 12, 13, 14, 15, 16, 17,
    21, 22, 23, 24, 25, 26, 27, 28, 29,
    31, 32, 33, 35,
    41, 42, 43,
    50, 51, 52, 53
)
