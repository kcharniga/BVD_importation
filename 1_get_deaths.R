# Get death data
# This code was updated from ECDC report
# 12 Aug 2026

library(dplyr)
library(tidyr)
library(zoo)

# Includes SitRep 82; INSP website has been down so a little outdated
# Confirmed deaths
# Note that the next line downloads the live dataset, which continues to be updated
# we will read in the historical dataset instead, which we saved on Aug 12
#deaths <- read.csv("https://raw.githubusercontent.com/INRB-UMIE/Ebola_DRC_2026/main/data/insp_sitrep/processed/insp_sitrep__cumulative_confirmed_deaths__daily.csv")
#saveRDS(deaths, "insp_deaths_from_live_dataset_12Aug.RDS")
deaths <- readRDS("insp_deaths_from_live_dataset_12Aug.RDS")

sort(unique(deaths$nom))

# Healthzones in Tshopo and South Kivu (not much transmission) including spelling variations
# list might be incomplete as latest few SitReps not available (pdfs don't work)
sk_tshop <- c("Miti Murhesa", "Miti-Murhesa", "Kabondo", "Lubunga","Lubunga (Tshopo)", 
              "Makiso Kisangani", "Makiso-Kisangani", "Mangobo", "Wanierukula")

# health zones in all the affected provinces according to the latest SitRep (82),
# not including those in South Kivu and Tshopo
                 # Haut Uele, N=5
affected_hz <- c("Boma Mangbetu", "Isiro", "Pawa", "Rungu", "Wamba", 
                 # Ituri
                 "Aru", "Aungba", "Bambu", "Bunia", "Damas", "Drodro", "Gety", "Gethy", "Kilo", "Komanda", "Lita", "Logo",
                 "Mambasa", "Mangala", "Mongbwalu", "Nizi", "Nyankunde", "Rimba", "Rwampara", "Tchomia", "Kambala", 
                 "Nia Nia", "Nia-Nia", "Fataki", "Mandima", "Lolwa", "Boga", "Ariwara", "Mahagi", "Adja",
                 # North Kivu
                 "Beni", "Butembo", "Goma", "Kalunguta", "Katwa", "Kyondo", "Oicha", "Vuhovi", "Mabalako",
                 "Masereka",  "Musienene","Lubero")

df_affected <- deaths |>
  filter(nom %in% affected_hz)

# Check
check <- deaths |>
  filter(!(nom %in% df_affected$nom))

sort(table(check$nom, exclude = F))


table(df_affected$cumulative_confirmed_deaths)

# Fix data error
df_affected$cumulative_confirmed_deaths[df_affected$cumulative_confirmed_deaths == "1]"] <- "1"

daily_total <- df_affected |>
  mutate(
    date = as.Date(date, format = "%Y-%m-%d"),
    cumulative_confirmed_deaths = na_if(cumulative_confirmed_deaths, "ND")) |>
  filter(!(is.na(cumulative_confirmed_deaths))) |>
  mutate(cumulative_confirmed_deaths = as.numeric(cumulative_confirmed_deaths)) |>
  group_by(date) |>
  summarise(
    total_cumulative = if (all(is.na(cumulative_confirmed_deaths))) NA_real_
    else sum(cumulative_confirmed_deaths, na.rm = TRUE)
  ) |>
  arrange(date) |>
  filter(!(is.na(total_cumulative))) |>
  filter(total_cumulative > 0)

## SOME NEW VALUES COULD BE LOWER, NOT POSSIBLE. TAKE LATEST
daily_total=daily_total |>
  arrange(date) |>
  mutate(
    total_cumulative = zoo::na.locf(total_cumulative, na.rm = FALSE),
    total_cumulative = cummax(total_cumulative)
  )


daily_total_filled <- daily_total |>
  complete(date = seq(min(date), max(date), by = "day")) |>
  arrange(date) |>
  fill(total_cumulative, .direction = "down")


daily_total_filled = daily_total_filled |> 
  mutate(
    daily_deaths = total_cumulative - lag(total_cumulative)
  ) 

daily_total_filled$daily_deaths[1] <- daily_total_filled$total_cumulative[1]

daily_total_filled <- daily_total_filled[1:70,]

daily_total_filled$flag <- sort(rep(1:10,7))

weekly_data <- daily_total_filled |>
  group_by(flag) |>
  summarise(deaths = sum(daily_deaths))

weekly_data <- weekly_data |>
  mutate(time = seq(7, 70, by = 7)) |>
  select(-flag)

# Most recent week is not complete (last deaths recorded Aug 4)
# So the last data point in weekly data is July 29

#saveRDS(weekly_data, "weekly_death_data12Aug.RDS")
