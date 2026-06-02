//! TUI dashboard rendering for spectral graph analysis.

use crate::spectral::SpectralProbe;
use ratatui::{
    buffer::Buffer,
    layout::{Constraint, Layout, Rect},
    style::{Color, Modifier, Style},
    text::{Line, Span},
    widgets::{
        Block, Gauge, List, Paragraph,
        Widget, Wrap,
    },
};

// ---------------------------------------------------------------------------
// Display modes
// ---------------------------------------------------------------------------

/// Which spectral view to display.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DisplayMode {
    /// Show adjacency matrix heat map + Fiedler bar chart.
    Adjacency,
    /// Show community clusters.
    Communities,
    /// Show Fiedler vector details.
    Fiedler,
    /// Show effective resistance rankings.
    Resistance,
}

impl DisplayMode {
    pub fn next(self) -> Self {
        match self {
            Self::Adjacency => Self::Communities,
            Self::Communities => Self::Fiedler,
            Self::Fiedler => Self::Resistance,
            Self::Resistance => Self::Adjacency,
        }
    }

    pub fn prev(self) -> Self {
        match self {
            Self::Adjacency => Self::Resistance,
            Self::Communities => Self::Adjacency,
            Self::Fiedler => Self::Communities,
            Self::Resistance => Self::Fiedler,
        }
    }
}

// ---------------------------------------------------------------------------
// Color palette for communities
// ---------------------------------------------------------------------------

const COMMUNITY_COLORS: &[Color] = &[
    Color::Cyan,
    Color::Magenta,
    Color::Yellow,
    Color::Green,
    Color::Red,
    Color::Blue,
    Color::LightCyan,
    Color::LightMagenta,
    Color::LightYellow,
    Color::LightGreen,
];

fn community_color(label: usize) -> Color {
    COMMUNITY_COLORS[label % COMMUNITY_COLORS.len()]
}

// ---------------------------------------------------------------------------
// Block characters for heat map intensity
// ---------------------------------------------------------------------------

const HEAT_CHARS: &[char] = &[' ', '░', '▒', '▓', '█'];

fn heat_char(value: f64) -> char {
    let idx = (value * 4.0).round().clamp(0.0, 4.0) as usize;
    HEAT_CHARS[idx]
}

#[allow(dead_code)]
const BAR_CHARS: &[char] = &['▁', '▂', '▃', '▄', '▅', '▆', '▇', '█'];

#[allow(dead_code)]
fn bar_char(value: f64) -> char {
    let idx = (value * 7.0).round().clamp(0.0, 7.0) as usize;
    BAR_CHARS[idx]
}

// ---------------------------------------------------------------------------
// SpectralDashboard widget
// ---------------------------------------------------------------------------

/// Renders a `SpectralProbe` as a full-screen terminal dashboard.
pub struct SpectralDashboard<'a> {
    probe: &'a SpectralProbe,
    mode: DisplayMode,
}

impl<'a> SpectralDashboard<'a> {
    pub fn new(probe: &'a SpectralProbe) -> Self {
        Self {
            probe,
            mode: DisplayMode::Adjacency,
        }
    }

    pub fn set_mode(&mut self, mode: DisplayMode) {
        self.mode = mode;
    }

    pub fn mode(&self) -> DisplayMode {
        self.mode
    }
}

impl Widget for &SpectralDashboard<'_> {
    fn render(self, area: Rect, buf: &mut Buffer) {
        let outer = Block::bordered()
            .title(" Spectral Graph Dashboard ")
            .title_alignment(ratatui::layout::Alignment::Center)
            .style(Style::default().fg(Color::White));

        let inner = outer.inner(area);
        outer.render(area, buf);

        if inner.width < 40 || inner.height < 10 {
            let msg = Paragraph::new("Terminal too small (min 40×10)").centered();
            msg.render(inner, buf);
            return;
        }

        match self.mode {
            DisplayMode::Adjacency => self.render_adjacency_view(inner, buf),
            DisplayMode::Communities => self.render_communities_view(inner, buf),
            DisplayMode::Fiedler => self.render_fiedler_view(inner, buf),
            DisplayMode::Resistance => self.render_resistance_view(inner, buf),
        }
    }
}

// ---------------------------------------------------------------------------
// Mode-specific rendering
// ---------------------------------------------------------------------------

impl SpectralDashboard<'_> {
    fn render_adjacency_view(&self, area: Rect, buf: &mut Buffer) {
        let chunks = Layout::vertical([
            Constraint::Length(2),  // info line
            Constraint::Ratio(1, 2), // heat map
            Constraint::Ratio(1, 2), // Fiedler bar chart + Cheeger gauge
        ])
        .split(area);

        // --- Info line ---
        let info = Line::from(vec![
            Span::styled(" [a] Adjacency  ", Style::default().fg(Color::Cyan).add_modifier(Modifier::BOLD)),
            Span::raw("[c] Communities  "),
            Span::raw("[f] Fiedler  "),
            Span::raw("[r] Resistance  "),
            Span::styled("[q] Quit", Style::default().fg(Color::Red)),
        ]);
        Paragraph::new(info).render(chunks[0], buf);

        // --- Heat map ---
        self.render_adjacency_heatmap(chunks[1], buf);

        // --- Fiedler bar + Cheeger ---
        self.render_fiedler_bar_and_cheeger(chunks[2], buf);
    }

    fn render_communities_view(&self, area: Rect, buf: &mut Buffer) {
        let chunks = Layout::vertical([
            Constraint::Length(2),
            Constraint::Min(3),
            Constraint::Ratio(1, 2),
        ])
        .split(area);

        let info = Line::from(vec![
            Span::raw("[a] Adjacency  "),
            Span::styled(" [c] Communities  ", Style::default().fg(Color::Cyan).add_modifier(Modifier::BOLD)),
            Span::raw("[f] Fiedler  "),
            Span::raw("[r] Resistance  "),
            Span::styled("[q] Quit", Style::default().fg(Color::Red)),
        ]);
        Paragraph::new(info).render(chunks[0], buf);

        // Community summary
        let mut lines = Vec::new();
        lines.push(Line::from(vec![
            Span::styled(
                format!(" Communities detected: {}", self.probe.num_communities),
                Style::default().add_modifier(Modifier::BOLD),
            ),
        ]));
        let mut sorted_labels: Vec<&usize> = self.probe.communities.keys().collect();
        sorted_labels.sort();
        for &label in sorted_labels {
            if let Some(members) = self.probe.communities.get(&label) {
                let color = community_color(label);
                let member_str = if members.len() <= 12 {
                    members
                        .iter()
                        .map(|i| format!("v{}", i))
                        .collect::<Vec<_>>()
                        .join(", ")
                } else {
                    format!(
                        "{} vertices: v{}..v{}",
                        members.len(),
                        members.first().unwrap_or(&0),
                        members.last().unwrap_or(&0),
                    )
                };
                lines.push(Line::from(vec![
                    Span::styled(format!(" ● Cluster {}", label), Style::default().fg(color)),
                    Span::raw(format!(" ({} nodes): {}", members.len(), member_str)),
                ]));
            }
        }

        let list = List::new(lines).block(
            Block::bordered().title(" Community Detection "),
        );
        list.render(chunks[1], buf);

        // Show spectral gap and Cheeger
        let stats = Paragraph::new(vec![
            Line::from(format!(" Spectral gap:       {:.6}", self.probe.spectral_gap)),
            Line::from(format!(" Cheeger constant:   {:.6}", self.probe.cheeger_constant)),
            Line::from(format!(" Fiedler value:      {:.6}", self.probe.fiedler_value)),
            Line::from(format!(" Graph size:         {} vertices", self.probe.n)),
        ])
        .block(Block::bordered().title(" Spectral Statistics "))
        .wrap(Wrap { trim: false });
        stats.render(chunks[2], buf);
    }

    fn render_fiedler_view(&self, area: Rect, buf: &mut Buffer) {
        let chunks = Layout::vertical([
            Constraint::Length(2),
            Constraint::Ratio(1, 3),
            Constraint::Ratio(2, 3),
        ])
        .split(area);

        let info = Line::from(vec![
            Span::raw("[a] Adjacency  "),
            Span::raw("[c] Communities  "),
            Span::styled(" [f] Fiedler  ", Style::default().fg(Color::Cyan).add_modifier(Modifier::BOLD)),
            Span::raw("[r] Resistance  "),
            Span::styled("[q] Quit", Style::default().fg(Color::Red)),
        ]);
        Paragraph::new(info).render(chunks[0], buf);

        // Fiedler vector detail
        let n = self.probe.n;
        let fv = &self.probe.fiedler_vector;
        let min = fv.iter().cloned().fold(f64::INFINITY, f64::min);
        let max = fv.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let range = (max - min).max(1e-10);

        let mut lines = vec![
            Line::from(Span::styled(
                format!(
                    " Fiedler value λ₂ = {:.6}",
                    self.probe.fiedler_value
                ),
                Style::default().add_modifier(Modifier::BOLD),
            )),
            Line::from(format!(" Min: {:.6}   Max: {:.6}", min, max)),
            Line::from(String::new()),
        ];

        // Horizontal bar chart for Fiedler vector values
        let bar_width = (chunks[2].width as usize).saturating_sub(6);
        if bar_width > 4 {
            for i in 0..n {
                let val = fv[i];
                let normalized = (val - min) / range;
                let bar_len = (normalized * bar_width as f64).round() as usize;
                let bar: String = (0..bar_len).map(|_| '█').collect();
                let value_str = format!(" {:>6.4}", val);
                lines.push(Line::from(vec![
                    Span::styled(
                        format!(" v{i:>2}"),
                        Style::default().fg(if val >= 0.0 { Color::Green } else { Color::Red }),
                    ),
                    Span::raw(" │"),
                    Span::styled(bar, Style::default().fg(if val >= 0.0 { Color::Green } else { Color::Red })),
                    Span::raw(value_str),
                ]));
            }
        }

        let list = List::new(lines).block(
            Block::bordered().title(" Fiedler Vector "),
        );
        list.render(chunks[1], buf);

        // Cheeger gauge
        let gauge_block = Block::bordered().title(" Cheeger Constant ");
        let cheeger_area = chunks[2];
        gauge_block.render(cheeger_area, buf);
        let gauge_inner = Rect {
            x: cheeger_area.x + 2,
            y: cheeger_area.y + cheeger_area.height / 2 - 1,
            width: cheeger_area.width.saturating_sub(4).max(1),
            height: 3,
        };
        if gauge_inner.width >= 10 {
            Gauge::default()
                .ratio(self.probe.cheeger_constant.min(1.0))
                .label(format!(
                    " h(G) = {:.6} ",
                    self.probe.cheeger_constant
                ))
                .style(Style::default().fg(Color::Yellow))
                .gauge_style(
                    Style::default()
                        .fg(Color::White)
                        .bg(Color::DarkGray),
                )
                .render(gauge_inner, buf);
        }
    }

    fn render_resistance_view(&self, area: Rect, buf: &mut Buffer) {
        let chunks = Layout::vertical([
            Constraint::Length(2),
            Constraint::Min(3),
            Constraint::Ratio(1, 2),
        ])
        .split(area);

        let info = Line::from(vec![
            Span::raw("[a] Adjacency  "),
            Span::raw("[c] Communities  "),
            Span::raw("[f] Fiedler  "),
            Span::styled(" [r] Resistance  ", Style::default().fg(Color::Cyan).add_modifier(Modifier::BOLD)),
            Span::styled("[q] Quit", Style::default().fg(Color::Red)),
        ]);
        Paragraph::new(info).render(chunks[0], buf);

        // Node importance ranking by effective resistance
        let mut lines = vec![
            Line::from(Span::styled(
                " Node Importance by Effective Resistance",
                Style::default().add_modifier(Modifier::BOLD),
            )),
            Line::from(Span::styled(
                " (lower total R = more central node)",
                Style::default().fg(Color::DarkGray),
            )),
            Line::from(String::new()),
        ];

        // Compute max total for normalization
        let max_total = self.probe.resistance_rank.last().map(|(_, v)| *v).unwrap_or(1.0);
        let max_bar_width = chunks[1].width as usize / 2;

        for &(node, total_r) in &self.probe.resistance_rank {
            let bar_len = if max_total > 0.0 {
                ((1.0 - total_r / max_total) * max_bar_width as f64).round() as usize
            } else {
                0
            };
            let bar: String = (0..bar_len.min(max_bar_width)).map(|_| '▓').collect();
            let frac = total_r / max_total;
            lines.push(Line::from(vec![
                Span::styled(format!(" v{node:>2}"), Style::default().fg(Color::LightCyan)),
                Span::raw("  "),
                Span::styled(bar, Style::default().fg(Color::Green)),
                Span::raw(format!(" {:.4} (top {:.0}%)", total_r, (1.0 - frac) * 100.0)),
            ]));
        }

        let list = List::new(lines).block(
            Block::bordered().title(" Effective Resistance Rankings "),
        );
        list.render(chunks[1], buf);

        // Heat map of the resistance matrix
        self.render_resistance_heatmap(chunks[2], buf);
    }
}

// ---------------------------------------------------------------------------
// Internal helpers
// ---------------------------------------------------------------------------

impl SpectralDashboard<'_> {
    fn render_adjacency_heatmap(&self, area: Rect, buf: &mut Buffer) {
        let block = Block::bordered().title(" Adjacency Matrix ");
        let inner = block.inner(area);
        block.render(area, buf);

        let max_display = inner.width.min(inner.height).min(self.probe.n as u16);
        if max_display < 3 {
            return;
        }

        let n = self.probe.n;
        // Downsample if graph is larger than display area
        let step = (n / max_display as usize).max(1);

        for y in 0..max_display {
            for x in 0..max_display {
                let i = (y as usize) * step;
                let j = (x as usize) * step;
                if i < n && j < n {
                    let val = self.probe.adjacency[[i, j]];
                    match val {
                        v if v > 0.5 => {
                            let cell_style = if i == j {
                                Style::default().fg(Color::DarkGray)
                            } else {
                                Style::default().fg(Color::Cyan)
                            };
                            buf[(inner.x + x, inner.y + y)]
                                .set_symbol("█")
                                .set_style(cell_style);
                        }
                        v if v > 0.0 => {
                            buf[(inner.x + x, inner.y + y)]
                                .set_symbol("▒")
                                .set_style(Style::default().fg(Color::DarkGray));
                        }
                        _ => {
                            buf[(inner.x + x, inner.y + y)]
                                .set_symbol("·")
                                .set_style(Style::default().fg(Color::DarkGray));
                        }
                    }
                }
            }
        }

        // Label
        if inner.height >= 2 {
            let label = format!(" n={}  ", n);
            for (offset, c) in label.chars().enumerate() {
                let x = inner.x + max_display.saturating_sub(label.len() as u16) + offset as u16;
                let y = inner.y + max_display - 1;
                if x < area.right() {
                    buf[(x, y)]
                        .set_symbol(&c.to_string())
                        .set_style(Style::default().fg(Color::DarkGray));
                }
            }
        }
    }

    fn render_fiedler_bar_and_cheeger(&self, area: Rect, buf: &mut Buffer) {
        let chunks = Layout::horizontal([
            Constraint::Percentage(60),
            Constraint::Percentage(40),
        ])
        .split(area);

        // Fiedler vector as a horizontal bar
        let fv = &self.probe.fiedler_vector;
        let n = self.probe.n;
        let min = fv.iter().cloned().fold(f64::INFINITY, f64::min);
        let max = fv.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let range = (max - min).max(1e-10);

        let bar_block = Block::bordered().title(" Fiedler Vector ");
        let bar_inner = bar_block.inner(chunks[0]);
        bar_block.render(chunks[0], buf);

        let bar_width = bar_inner.width as usize;
        let bar_height = bar_inner.height as usize;
        let max_bars = (n - 1).min(bar_width.saturating_sub(2));

        if max_bars > 1 && bar_height >= 3 {
            // Render as vertical bars going from bottom
            for x in 0..max_bars {
                let idx = (x * (n - 1) / max_bars.max(1)).min(n - 1);
                let val = fv[idx];
                let normalized = (val - min) / range;
                let bar_h = (normalized * (bar_height - 3) as f64).round() as usize;

                for y in 0..(bar_height - 2).min(bar_h) {
                    let cell_y = bar_inner.y + bar_height as u16 - 2u16 - y as u16;
                    if cell_y >= bar_inner.y {
                        buf[(bar_inner.x + 1 + x as u16, cell_y)]
                            .set_symbol("█")
                            .set_style(
                                Style::default()
                                    .fg(if val >= 0.0 { Color::Green } else { Color::Red }),
                            );
                    }
                }
            }
        }

        // Cheeger gauge
        let gauge_block = Block::bordered().title(" Cheeger ");
        let gauge_inner = gauge_block.inner(chunks[1]);
        gauge_block.render(chunks[1], buf);

        if gauge_inner.height >= 5 {
            let gauge_y = gauge_inner.y + gauge_inner.height / 2 - 1;
            let gauge_rect = Rect {
                x: gauge_inner.x + 1,
                y: gauge_y,
                width: gauge_inner.width.saturating_sub(2).max(1),
                height: 3,
            };
            Gauge::default()
                .ratio(self.probe.cheeger_constant.min(1.0))
                .label(format!(" h(G)={:.4} ", self.probe.cheeger_constant))
                .style(Style::default().fg(Color::Yellow))
                .gauge_style(Style::default().fg(Color::White).bg(Color::DarkGray))
                .render(gauge_rect, buf);
        }
    }

    fn render_resistance_heatmap(&self, area: Rect, buf: &mut Buffer) {
        let block = Block::bordered().title(" Resistance Matrix Heat ");

        let max_display = area.width.min(area.height).min(self.probe.n as u16 + 2);
        let heat_area = Rect {
            x: area.x + 1,
            y: area.y + 1,
            width: max_display.min(area.width.saturating_sub(2)),
            height: max_display.min(area.height.saturating_sub(2)),
        };

        block.render(area, buf);

        let n = self.probe.n;
        if n < 2 || heat_area.width < 2 || heat_area.height < 2 {
            return;
        }

        // Find max resistance for normalization
        let max_r = self
            .probe
            .effective_resistance
            .iter()
            .cloned()
            .fold(0.0f64, f64::max);

        let step = (n / heat_area.width.max(1) as usize).max(1);

        for y in 0..heat_area.height {
            for x in 0..heat_area.width {
                let i = (y as usize) * step;
                let j = (x as usize) * step;
                if i < n && j < n {
                    let val = self.probe.effective_resistance[[i, j]];
                    let intensity = if max_r > 0.0 {
                        (val / max_r).clamp(0.0, 1.0)
                    } else {
                        0.0
                    };
                    buf[(heat_area.x + x, heat_area.y + y)]
                        .set_symbol(&heat_char(intensity).to_string())
                        .set_style(Style::default().fg(Color::LightMagenta));
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;
    use crate::spectral::{barbell, cycle, erdos_renyi, path, SpectralProbe};

    fn test_area(w: u16, h: u16) -> Rect {
        Rect { x: 0, y: 0, width: w, height: h }
    }

    #[test]
    fn test_dashboard_new() {
        let probe = SpectralProbe::from_adjacency(cycle(6));
        let _dash = SpectralDashboard::new(&probe);
    }

    #[test]
    fn test_heat_char_values() {
        assert_eq!(heat_char(0.0), ' ');
        assert_eq!(heat_char(0.3), '░');
        assert_eq!(heat_char(0.5), '▒');
        assert_eq!(heat_char(0.75), '▓');
        assert_eq!(heat_char(1.0), '█');
    }

    #[test]
    fn test_bar_char_values() {
        let valid = ['▁', '▂', '▃', '▄', '▅', '▆', '▇', '█'];
        assert!(valid.contains(&bar_char(0.0)));
        assert!(valid.contains(&bar_char(0.5)));
        assert!(valid.contains(&bar_char(1.0)));
    }

    #[test]
    fn test_display_mode_cycle() {
        let m = DisplayMode::Adjacency;
        assert_eq!(m.next(), DisplayMode::Communities);
    }

    #[test]
    fn test_community_color_palette() {
        for i in 0..20 {
            let c = community_color(i);
            // Should not panic
            let _ = format!("{:?}", c);
        }
    }

    #[test]
    fn test_render_adjacency_small_terminal() {
        let probe = SpectralProbe::from_adjacency(cycle(6));
        let dash = SpectralDashboard::new(&probe);
        let mut buf = Buffer::empty(test_area(30, 8));
        dash.render(test_area(30, 8), &mut buf);
        let rendered: String = buf.content.iter().map(|c| c.symbol()).collect();
        assert!(rendered.contains("small") || rendered.contains("Terminal"));
    }

    #[test]
    fn test_render_adjacency_normal_terminal() {
        let probe = SpectralProbe::from_adjacency(cycle(8));
        let dash = SpectralDashboard::new(&probe);
        let mut buf = Buffer::empty(test_area(80, 30));
        dash.render(test_area(80, 30), &mut buf);
        // Should render matrix info
        let rendered: String = buf.content.iter().map(|c| c.symbol()).collect();
        assert!(rendered.contains("Spectral"));
    }

    #[test]
    fn test_render_communities() {
        let probe = SpectralProbe::from_adjacency(barbell(3, 1));
        let mut dash = SpectralDashboard::new(&probe);
        dash.set_mode(DisplayMode::Communities);
        let mut buf = Buffer::empty(test_area(80, 30));
        dash.render(test_area(80, 30), &mut buf);
    }

    #[test]
    fn test_render_fiedler() {
        let probe = SpectralProbe::from_adjacency(path(6));
        let mut dash = SpectralDashboard::new(&probe);
        dash.set_mode(DisplayMode::Fiedler);
        let mut buf = Buffer::empty(test_area(80, 30));
        dash.render(test_area(80, 30), &mut buf);
    }

    #[test]
    fn test_render_resistance() {
        let probe = SpectralProbe::from_adjacency(cycle(6));
        let mut dash = SpectralDashboard::new(&probe);
        dash.set_mode(DisplayMode::Resistance);
        let mut buf = Buffer::empty(test_area(80, 30));
        dash.render(test_area(80, 30), &mut buf);
    }

    #[test]
    fn test_all_modes_render() {
        let probe = SpectralProbe::from_adjacency(erdos_renyi(10, 0.4));
        for mode in &[
            DisplayMode::Adjacency,
            DisplayMode::Communities,
            DisplayMode::Fiedler,
            DisplayMode::Resistance,
        ] {
            let mut dash = SpectralDashboard::new(&probe);
            dash.set_mode(*mode);
            let mut buf = Buffer::empty(test_area(120, 40));
            dash.render(test_area(120, 40), &mut buf);
        }
    }

    #[test]
    fn test_heat_map_widget_does_not_panic_large() {
        let probe = SpectralProbe::from_adjacency(erdos_renyi(50, 0.2));
        let dash = SpectralDashboard::new(&probe);
        let mut buf = Buffer::empty(test_area(200, 80));
        dash.render(test_area(200, 80), &mut buf);
    }

    #[test]
    fn test_heat_map_widget_does_not_panic_tiny() {
        let probe = SpectralProbe::from_adjacency(cycle(6));
        let dash = SpectralDashboard::new(&probe);
        let mut buf = Buffer::empty(test_area(1, 1));
        dash.render(test_area(1, 1), &mut buf);
    }

    #[test]
    fn test_empty_probe_rendering() {
        let probe = SpectralProbe::from_adjacency(path(3));
        let dash = SpectralDashboard::new(&probe);
        let mut buf = Buffer::empty(test_area(60, 20));
        dash.render(test_area(60, 20), &mut buf);
    }

    #[test]
    fn test_resistance_heatmap_renders_block_chars() {
        let probe = SpectralProbe::from_adjacency(cycle(8));
        let mut dash = SpectralDashboard::new(&probe);
        dash.set_mode(DisplayMode::Resistance);
        let mut buf = Buffer::empty(test_area(60, 25));
        dash.render(test_area(60, 25), &mut buf);
        let rendered: String = buf.content.iter().map(|c| c.symbol()).collect();
        assert!(rendered.contains("▓") || rendered.contains("▒") || rendered.contains("░"));
    }
}
