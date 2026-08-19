library(here)
library(ggplot2)
library(ggsci)
library(scales)
library(svglite)

svglite("FigS6.svg",width=6,height=5)

data <- matrix(c(6944, 1587,  2322,  230,                           # Annotated
                 1758,  582,  1687,  701,                           # Not annotated
                 8702, 2169,  4009,  931), ncol = 4, byrow = TRUE)  # Total OGs
Pratios <- data[1, ] / data[3, ]
Aratios <- data[2, ] / data[3, ]
ratios <- c(Pratios,Aratios)

df <- data.frame(
  Type   = c("Core","Softcore","Accessory","Singleton","Core","Softcore","Accessory","Singleton"),
  IPR    = c("Annotated","Annotated","Annotated","Annotated","Not annotated","Not annotated","Not annotated","Not annotated"),
  Percentage = ratios,
  Count  = c("6,944","1,587","2,322","230","1,758","582","1,687","701")
)

colors <- c("Annotated"="#117733", "Not annotated"="#BDBDBD")

plot <- ggplot(df, aes(x = Type, y = Percentage, fill = IPR)) +
  geom_bar(stat = "identity", position = position_fill(reverse = TRUE)) +
  geom_text(aes(label = Count), position = position_fill(0.5, reverse = TRUE), color = "black", size = 6) +
  scale_y_continuous(labels = percent) +
  scale_x_discrete(limits=c("Core","Softcore","Accessory","Singleton")) +
  scale_fill_manual(values=colors, breaks=c("Annotated","Not annotated")) +
  scale_y_continuous(labels = scales::percent_format(scale = 100), expand = c(0, 0)) +
  labs(fill="InterPro domain") +
  theme_test() +
  theme(
    panel.background = element_rect(fill="white", color="black"),
    axis.title.x = element_blank()
  )

plot

dev.off()
