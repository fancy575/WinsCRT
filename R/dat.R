#' Example prioritized event-log dataset
#'
#' `dat` is an example longitudinal event-log dataset for demonstrating
#' `WinsCRT()`.
#'
#' Status coding convention:
#' \itemize{
#'   \item \code{st = 0}: censoring / terminal no event
#'   \item positive integers denote event types
#'   \item larger positive value indicates higher priority
#' }
#'
#' Columns:
#' \itemize{
#'   \item \code{clu}: cluster ID
#'   \item \code{id}: subject ID within cluster
#'   \item \code{trt}: cluster treatment indicator (0/1)
#'   \item \code{t}: event/censoring time
#'   \item \code{st}: event status / priority code
#' }
#'
#' @format A data frame with columns \code{clu}, \code{id}, \code{trt}, \code{t}, \code{st}.
#' @usage data(dat)
"dat"
