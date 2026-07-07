library(quantmod)

getSymbols("AAPL",
           src = "yahoo",
           from = "1990-01-01",
           to = Sys.Date(),
           periodicity = "daily")

aapl_brut <- AAPL
colnames(aapl) <- c("Open", "High", "Low", "Close", "Volume", "Adjusted")

# Transform the xts into data.frame with a "date" column
aapl <- data.frame(date = index(aapl_brut), coredata(aapl_brut))

head(aapl)
write.csv(aapl, file = "aapl.csv", row.names = FALSE)
