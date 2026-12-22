# Select the two wind samples of the paper, saved in paper/artifacts/wind, from
# the file risoe_m_all.nc of https://doi.org/10.11583/DTU.14153204.v1.
#
#   Rscript real_data/wind/data.R risoe_m_all.nc OUTPUT_DIR

args <- commandArgs(TRUE)
dir.create(args[2], recursive = TRUE, showWarnings = FALSE)

# Speed and direction at a height of 77 m, every ten minutes
nc <- ncdf4::nc_open(args[1])
stopifnot(nc$dim$time$units == "minutes since 1995-11-20 16:25:00")
start <- as.POSIXct("1995-11-20 16:25:00", tz = "UTC")
datetime <- start + 60 * nc$dim$time$vals
time <- as.POSIXlt(datetime)
wind <- data.frame(datetime, year = time$year + 1900, month = time$mon + 1,
                   day = time$mday, speed = ncdf4::ncvar_get(nc, "ws77"),
                   theta_deg = ncdf4::ncvar_get(nc, "wd77"))

# The record closest to noon of every fourth day of the month in 1996-2004
from_noon <- abs(time$hour + time$min / 60 - 12)
wind <- wind[order(as.Date(datetime), from_noon), ]
wind <- subset(wind, !duplicated(as.Date(datetime)) & year %in% 1996:2004 &
                 day %in% seq(4, 28, by = 4))

for (months in list(5:7, c(11, 12, 1))) {
  x <- subset(wind, month %in% months & is.finite(theta_deg) & speed > 0)
  # Point of the hyperboloid at distance r = speed / mean(speed) from the origin
  # in the direction theta
  x$r <- x$speed / mean(x$speed)
  x$theta <- x$theta_deg * pi / 180
  x$x0 <- cosh(x$r)
  x$x1 <- sinh(x$r) * cos(x$theta)
  x$x2 <- sinh(x$r) * sin(x$theta)
  name <- paste(tolower(month.abb[months]), collapse = "_")
  write.csv(x, file.path(args[2], paste0(name, "_77m_start4.csv")),
            row.names = FALSE)
}
