box::use(
  dplyr[select, inner_join],
  cosmix.data[cosmix_cases, cosmix_pesticides]
)

#' @export
import <- function() {
  cosmix_cases |>
    select(-c(pesticide, pesticide_type)) |>
    inner_join(cosmix_pesticides, by = "casrn")
}
