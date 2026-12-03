# Population size of three affected provinces
# 12 Aug 2026

library(stringr)
library(dplyr)

#url <- "https://github.com/INRB-UMIE/BDBV2026-Data/tree/main/data/worldpop/processed/worldpop__pop_count__static.csv"
# saved, local version of the above dataset
pop <- read.csv("world_pop.csv")

pop <- unlist(str_split(pop$nom..pop_count., ",", n = Inf, simplify = TRUE))
colnames(pop) <- c("health_zone","pop")
pop <- data.frame(pop)
pop$pop <- round(as.numeric(gsub("\"", "", pop$pop)))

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

# Should be 45. # slight differences in spelling for Nia Nia (Nia-Nia) and Gety (Gethy)
pop_affected <- pop |>
  filter(health_zone %in% affected_hz)

df <- data.frame(affected_hz)
check <- df |>
filter(!(affected_hz %in% pop_affected$health_zone))

sum(pop_affected$pop) # 10071898

