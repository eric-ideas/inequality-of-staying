# Figures for Paper.tex. Model series come from screening_figures.py; data series
# come from existing output files. Run from the project root: Rscript paper_figures.R
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(cowplot); library(jsonlite)})

out <- 'output/paper_final/figures'
options(device = function(...) cairo_pdf(tempfile(fileext = '.pdf')))  # text metrics via Cairo, like the output
set_null_device('agg')   # cowplot measures text with ragg, which finds system fonts
dir.create(out, showWarnings = FALSE, recursive = TRUE)
md <- 'output/paper_final/model'

# Palette: validated categorical slots (high = blue, low = orange); ink and grid greys
col_high <- '#2a78d6'; col_low <- '#eb6834'
ink <- '#1a1a1a'; ink2 <- '#52514e'; grid_col <- '#e6e5e1'
font <- 'STIX Two Text'
type_cols <- c(High = col_high, Low = col_low)

theme_paper <- function() {
  theme_minimal(base_size = 9, base_family = font) +
    theme(text = element_text(colour = ink),
          axis.text = element_text(colour = ink2, size = 8),
          axis.title = element_text(size = 8.5),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.grid.major.y = element_line(colour = grid_col, linewidth = 0.3),
          axis.line.x = element_line(colour = ink2, linewidth = 0.3),
          axis.ticks.x = element_line(colour = ink2, linewidth = 0.3),
          axis.ticks.length = unit(2, 'pt'),
          strip.text = element_text(size = 8.5, hjust = 0, face = 'italic'),
          legend.position = 'top', legend.justification = 'left',
          legend.title = element_blank(), legend.text = element_text(size = 8),
          legend.key.height = unit(8, 'pt'), legend.margin = margin(0, 0, 0, 0),
          plot.margin = margin(4, 6, 2, 2))
}
save <- function(p, name, w, h) {
  ggsave(file.path(out, paste0(name, '.pdf')), p, width = w, height = h, device = cairo_pdf)
}
panel <- function(...) plot_grid(..., labels = c('(a)', '(b)', '(c)')[seq_len(...length())],
                                 label_fontfamily = font, label_fontface = 'plain', label_size = 9,
                                 hjust = 0, label_x = 0.01, align = 'h', axis = 'tb', nrow = 1)

# Figure 1(a): new-employer size by quintile of persistent earnings capacity
qp <- fread('output/destination_sorting/quintile_profile.csv')
f1a <- ggplot(qp, aes(Quintile, Data)) +
  geom_linerange(aes(ymin = Lower, ymax = Upper), colour = col_high, linewidth = 0.6) +
  geom_point(colour = col_high, size = 1.8) +
  scale_x_continuous(breaks = 1:5, labels = c('1\nlowest', 2:4, '5\nhighest')) +
  scale_y_continuous(limits = c(3.1, 4.2), breaks = seq(3.2, 4.2, 0.2)) +
  labs(x = 'Quintile of persistent earnings capacity', y = 'Log employees at first new employer') +
  theme_paper()

# Figure 1(b): two-year transitions, bottom vs top quartile, employer-change definition
dec <- fread('output/paper_final/stationary_decomposition_employer.csv')
dec <- dec[grepl('^Employer change', dec[[1]]) & dec[[2]] %in% c('Paper score quartiles', 'AFQT quartiles') &
           dec[[3]] %in% c('LU_Q1', 'LU_Q4', 'SU_Q1', 'SU_Q4', 'LS_Q1', 'LS_Q4', 'SL_Q1', 'SL_Q4')]
setnames(dec, 1:3, c('Version', 'Grouping', 'Quantity'))
flows <- c(SL = 'Small → large employer', LS = 'Large → small employer',
           SU = 'Small workplace → nonemployment', LU = 'Large workplace → nonemployment')
dec[, Flow := factor(flows[substr(Quantity, 1, 2)], levels = flows)]
dec[, Group := fifelse(grepl('Q1$', Quantity), 'Bottom quartile', 'Top quartile')]
dec[, Measure := factor(fifelse(Grouping == 'AFQT quartiles', 'AFQT', 'Persistent earnings capacity'),
                        levels = c('Persistent earnings capacity', 'AFQT'))]
dec[, y := as.numeric(Flow) + fifelse(Group == 'Top quartile', 0.14, -0.14)]
f1b <- ggplot(dec, aes(100 * Estimate, y, colour = Group, shape = Group)) +
  geom_errorbar(aes(xmin = 100 * Lower, xmax = 100 * Upper), width = 0, linewidth = 0.6, orientation = 'y') +
  geom_point(size = 1.9, fill = 'white', stroke = 0.7) +
  facet_wrap(~Measure, ncol = 1) +
  scale_colour_manual(values = c('Bottom quartile' = col_low, 'Top quartile' = col_high)) +
  scale_shape_manual(values = c('Bottom quartile' = 21, 'Top quartile' = 17)) +
  scale_y_continuous(breaks = 1:4, labels = levels(dec$Flow), limits = c(0.6, 4.4)) +
  scale_x_continuous(limits = c(3, 16), breaks = seq(4, 16, 4)) +
  labs(x = 'Two-year transition rate (%)', y = NULL) +
  theme_paper() +
  theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = grid_col, linewidth = 0.3),
        axis.text.y = element_text(colour = ink, size = 8))
save(panel(f1a, f1b, rel_widths = c(0.8, 1.2)), 'fig1_facts', 6.5, 3.2)

# Figure 2(a): profit per worker by firm rank (illustrative linear margin m(q) = q0 - q)
q0i <- 0.35; Wi <- 0.25; qHi <- q0i + Wi; qHi2 <- q0i + 1.5 * Wi
pr <- rbind(data.table(q = c(0, 1), y = q0i - c(0, 1), Line = 'low'),
            data.table(q = c(0, 1), y = qHi - c(0, 1), Line = 'high'),
            data.table(q = c(0, 1), y = qHi2 - c(0, 1), Line = 'high2'))
bands <- data.table(xmin = c(0, q0i, qHi, qHi2), xmax = c(q0i, qHi, qHi2, 1),
                    fill = c('#ffffff', '#e4eefa', '#f1f6fc', '#f3f2ee'),
                    lab = c('Hires every\napplicant', 'Hires only\nable workers', 'Added by\ncompression', 'Hires\nno one'))
lab_size <- 2.6; ytop <- 0.78
f2a <- ggplot() +
  geom_rect(data = bands, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = ytop, fill = I(fill))) +
  geom_text(data = bands, aes(x = (xmin + xmax) / 2, y = ytop + 0.02, label = lab), family = font, size = 2.35,
            colour = ink2, lineheight = 0.85, vjust = 0) +
  geom_hline(yintercept = 0, colour = ink2, linewidth = 0.35) +
  geom_line(data = pr, aes(q, y, colour = Line, linetype = Line), linewidth = 0.7) +
  scale_colour_manual(values = c(low = col_low, high = col_high, high2 = col_high), breaks = c('low', 'high', 'high2'),
                      labels = c('Low ability', 'High ability', 'High ability, more compression')) +
  scale_linetype_manual(values = c(low = 'solid', high = 'solid', high2 = '22'), breaks = c('low', 'high', 'high2'),
                        labels = c('Low ability', 'High ability', 'High ability, more compression')) +
  annotate('segment', x = 0.46, xend = 0.46, y = q0i - 0.46 + 0.012, yend = qHi - 0.46 - 0.012, colour = ink,
           linewidth = 0.35, arrow = arrow(ends = 'both', length = unit(3, 'pt'), type = 'closed')) +
  annotate('text', x = 0.475, y = -0.06, label = 'wedge W', family = font, size = lab_size,
           colour = ink, hjust = 0, vjust = 0.5) +
  scale_x_continuous(breaks = c(0, q0i, qHi, qHi2, 1), expand = c(0, 0),
                     labels = c('0', expression(q[0]), expression(q[H]), expression(q[H]*minute), '1')) +
  scale_y_continuous(breaks = 0, labels = '0', limits = c(-0.68, 0.93), expand = c(0, 0)) +
  labs(x = 'Firm rank q (higher base wage →)', y = 'Flow profit to the firm') +
  theme_paper() + theme(panel.grid.major.y = element_blank(), legend.key.width = unit(16, 'pt'),
                        legend.position = 'inside', legend.position.inside = c(0.02, 0.03),
                        legend.justification = c(0, 0), legend.direction = 'vertical',
                        legend.background = element_blank(), legend.key = element_blank())

# Figure 2(b): share of each type employed at or above each rank (calibrated model)
dn <- fread(file.path(md, 'fig_density.csv'))
pts <- fromJSON(file.path(md, 'fig_points.json'))
dn[, type := factor(type, levels = c('High', 'Low'))]
setorder(dn, type, q)
dn[, above := 100 * rev(cumsum(rev(density))) / sum(density), by = type]   # share at rank >= q
sh <- dn[, .(s = approx(q, above, xout = pts$large_cut)$y), by = type]
sH <- sh[type == 'High', s]; sL <- sh[type == 'Low', s]
lc <- pts$large_cut
f2b <- ggplot(dn[q <= pts$qH + 0.005], aes(q, above, colour = type, linetype = type)) +
  annotate('rect', xmin = lc, xmax = pts$qH, ymin = -Inf, ymax = Inf, fill = '#f1f0ec') +
  annotate('text', x = (lc + pts$qH) / 2, y = 101, label = 'Large\nworkplaces', family = font,
           size = 2.35, colour = ink2, vjust = 1, lineheight = 0.85) +
  geom_vline(xintercept = pts$q0, colour = ink2, linewidth = 0.3, linetype = '13') +
  geom_line(linewidth = 0.7) +
  annotate('segment', x = lc, xend = lc, y = sL, yend = sH, colour = ink, linewidth = 0.5) +
  annotate('point', x = lc, y = c(sH, sL), colour = c(col_high, col_low), size = 1.6) +
  annotate('segment', x = lc - 0.005, xend = 0.585, y = (sH + sL) / 2, yend = 30, colour = ink2, linewidth = 0.25) +
  annotate('text', x = 0.58, y = 30, family = font, size = 2.5, colour = ink, hjust = 1, vjust = 0.5,
           lineheight = 0.9,
           label = sprintf('At large workplaces:\n%.1f%% of high vs %.1f%% of low\nsorting gap = %.1f pp', sH, sL, sH - sL)) +
  scale_colour_manual(values = type_cols, labels = c('High-ability workers', 'Low-ability workers')) +
  scale_linetype_manual(values = c(High = 'solid', Low = '42'),
                        labels = c('High-ability workers', 'Low-ability workers')) +
  annotate('text', x = pts$q0 + 0.003, y = 72, label = 'q[0]', parse = TRUE, family = font,
           size = 2.6, colour = ink2, hjust = 0) +
  scale_x_continuous(limits = c(0, pts$qH + 0.005), breaks = c(0, 0.2, 0.4, 0.6, pts$qH),
                     labels = c('0', '0.2', '0.4', '0.6', expression(q[H]*' = 0.8'))) +
  scale_y_continuous(limits = c(0, 101), breaks = seq(0, 100, 25)) +
  labs(x = 'Firm rank q (active firms)', y = 'Employed at rank q or higher (%)') +
  theme_paper() + theme(legend.key.width = unit(16, 'pt'))
save(panel(f2a, f2b), 'fig2_model', 6.5, 2.9)

# Figure 3: sorting gap and move-rate gap, data vs models
mm <- data.table(
  Model = c('Endogenous search,\nadditive production', 'Complementary\nproduction (κ = 3)',
            'Compression,\nperfect screening', 'Compression,\ncalibrated'),
  x = c(1.31, 7.46, 100 * pts$perfect$LargeGap, 100 * pts$calibrated$LargeGap),
  y = c(0.00262, 0.01160, pts$perfect$EEGap, pts$calibrated$EEGap),
  shape = c(22, 24, 23, 21), hj = c(0, 1, 1, 0), nx = c(0.5, -0.5, -0.65, 0.5), ny = c(0.0009, 0.0006, -0.0003, -0.0012))
f3 <- ggplot() +
  annotate('rect', xmin = 9.04, xmax = 13.96, ymin = -0.00592, ymax = 0.01157, fill = col_high, alpha = 0.10) +
  geom_hline(yintercept = 0, colour = ink2, linewidth = 0.3) +
  annotate('segment', x = 11.5, xend = 11.5, y = -0.00592, yend = 0.01157, colour = col_high, linewidth = 0.6) +
  annotate('segment', x = 9.04, xend = 13.96, y = 0.00283, yend = 0.00283, colour = col_high, linewidth = 0.6) +
  annotate('point', x = 11.5, y = 0.00283, colour = col_high, size = 2.2) +
  annotate('text', x = 13.9, y = 0.0120, label = 'Data and 95% CIs', family = font, size = 2.9,
           colour = col_high, hjust = 1, vjust = 0) +
  annotate('segment', x = mm$x[3], y = mm$y[3], xend = mm$x[4] - 0.15, yend = mm$y[4] + 0.0004,
           colour = ink2, linewidth = 0.35, arrow = arrow(length = unit(4, 'pt'), type = 'closed')) +
  annotate('text', x = 10.2, y = -0.0035, label = 'more screening\nerror', family = font, size = 2.5,
           colour = ink2, hjust = 1, lineheight = 0.9, fontface = 'italic') +
  geom_point(data = mm, aes(x, y, shape = I(shape)), colour = ink, fill = 'white', size = 2.2, stroke = 0.7) +
  geom_text(data = mm, aes(x + nx, y + ny, label = Model, hjust = hj), family = font, size = 2.7,
            colour = ink, lineheight = 0.9) +
  scale_x_continuous(limits = c(0, 15), breaks = seq(0, 15, 3)) +
  scale_y_continuous(limits = c(-0.0105, 0.0135), breaks = seq(-0.01, 0.0125, 0.005)) +
  labs(x = 'Large-workplace share, high minus low (percentage points)',
       y = 'Direct moves per year, high minus low') +
  theme_paper() + theme(panel.grid.major.x = element_line(colour = grid_col, linewidth = 0.3))
save(f3, 'fig3_test', 4.6, 3.1)

# Figure 4: counterfactual outcomes along the compression wedge (computed points every 0.25)
wg <- fread(file.path(md, 'fig_wedge.csv'))[abs(wedge * 4 - round(wedge * 4)) < 1e-6]
xs <- scale_x_continuous(breaks = 0:2 * 1, limits = c(0, 2.5))
xl <- labs(x = 'Compression wedge (baseline = 1)')
marks <- function(p) p +
  geom_vline(xintercept = c(1, 1.5), colour = ink2, linewidth = 0.3, linetype = c('solid', '22'))
vlab <- function(y) list(
  annotate('text', x = 0.97, y = y, label = 'baseline', family = font, size = 2.3, colour = ink2, hjust = 1),
  annotate('text', x = 1.53, y = y, label = '×1.5', family = font, size = 2.3, colour = ink2, hjust = 0))
type_scales <- list(
  scale_colour_manual(values = type_cols, labels = c('High ability', 'Low ability')),
  scale_shape_manual(values = c(High = 16, Low = 1), labels = c('High ability', 'Low ability')),
  scale_linetype_manual(values = c(High = 'solid', Low = '42'), labels = c('High ability', 'Low ability')))
# Two panels: where each type works and how often it is unemployed. The rise in q_H with q* fixed
# is stated in the text rather than plotted.
sh <- melt(wg[, .(wedge, High = 100 * largeH, Low = 100 * largeL)], id.vars = 'wedge', variable.name = 'type')
f4b <- marks(ggplot(sh, aes(wedge, value, colour = type, linetype = type, shape = type)) +
  geom_line(linewidth = 0.7) + geom_point(size = 1, fill = 'white') + type_scales + xs + xl +
  labs(y = 'Employed at large workplaces (%)') + theme_paper() +
  theme(legend.key.width = unit(14, 'pt'))) + vlab(58)
u <- melt(wg[, .(wedge, High = 100 * uH, Low = 100 * uL)], id.vars = 'wedge', variable.name = 'type')
f4c <- marks(ggplot(u, aes(wedge, value, colour = type, linetype = type, shape = type)) +
  geom_line(linewidth = 0.7) + geom_point(size = 1, fill = 'white') + type_scales + xs + xl +
  labs(y = 'Unemployment rate (%)') + theme_paper() +
  theme(legend.key.width = unit(14, 'pt')))
leg <- get_legend(f4b)
top_room <- theme(legend.position = 'none', plot.margin = margin(14, 6, 2, 2))   # room for the panel labels
row <- plot_grid(f4b + top_room, f4c + top_room,
                 nrow = 1, align = 'h', axis = 'tb',
                 labels = c('(a)', '(b)'), label_fontfamily = font, label_fontface = 'plain',
                 label_size = 9, hjust = 0, label_x = 0.01)
save(plot_grid(leg, row, ncol = 1, rel_heights = c(0.08, 1)), 'fig4_counterfactual', 6.5, 2.8)

# Appendix figure: growth along the compression wedge
g <- melt(wg[, .(wedge, `B = 1` = 100 * g1, `B = 3` = 100 * g3)], id.vars = 'wedge', variable.name = 'slope')
fD <- marks(ggplot(g, aes(wedge, value, linetype = slope, shape = slope)) +
  geom_line(colour = ink, linewidth = 0.7) + geom_point(colour = ink, size = 1, fill = 'white') + xs + xl +
  scale_linetype_manual(values = c('B = 1' = 'solid', 'B = 3' = '42')) +
  scale_shape_manual(values = c('B = 1' = 16, 'B = 3' = 1)) +
  labs(y = 'Growth rate (% per year)') + theme_paper() + theme(legend.key.width = unit(14, 'pt')))
save(fD, 'figD_growth', 4.2, 2.8)
# Appendix figure: screening error from zero to its calibrated value, other parameters fixed
ep <- fread(file.path(md, 'fig_eps.csv'))
band <- function(lo, hi) annotate('rect', xmin = -Inf, xmax = Inf, ymin = lo, ymax = hi, fill = col_high, alpha = 0.10)
xe <- scale_x_continuous(breaks = seq(0, 0.4, 0.1))
xel <- labs(x = expression('Screening error ' * epsilon))
calv <- geom_vline(xintercept = max(ep$eps), colour = ink2, linewidth = 0.3)
dlab <- function(y) annotate('text', x = 0.005, y = y, label = 'Data 95% CI', family = font, size = 2.3,
                             colour = col_high, hjust = 0, vjust = 1)
fca <- ggplot(ep, aes(eps, 100 * LargeGap)) + band(9.04, 13.96) + calv + dlab(13.8) +
  geom_line(colour = ink, linewidth = 0.7) + xe + xel + scale_y_continuous(limits = c(0, 15)) +
  labs(y = 'Sorting gap (pp)') + theme_paper()
fcb <- ggplot(ep, aes(eps, EEGap)) + band(-0.00592, 0.01157) + calv + dlab(0.0118) +
  geom_hline(yintercept = 0, colour = ink2, linewidth = 0.3) +
  geom_line(colour = ink, linewidth = 0.7) + xe + xel + scale_y_continuous(limits = c(-0.008, 0.012)) +
  labs(y = 'Direct moves per year, high minus low') + theme_paper()
fcc <- ggplot(ep, aes(eps, EULargeRatio)) + band(1.02, 1.64) + calv + dlab(1.63) +
  geom_line(colour = ink, linewidth = 0.7) + xe + xel + scale_y_continuous(limits = c(0.9, 1.7)) +
  labs(y = 'Exit to unemployment, large, low/high') + theme_paper()
save(panel(fca, fcb, fcc), 'figC_screening', 6.5, 2.5)
cat('figures written to', out, '\n')
