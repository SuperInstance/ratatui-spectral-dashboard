//! `ratatui-spectral-dashboard` — terminal UI for spectral graph analysis.
//!
//! Renders a Ratatui dashboard that shows adjacency heat maps, Fiedler vectors,
//! community detection, Cheeger constants, and effective resistance.
//!
//! # Usage
//!
//! ```bash
//! cargo run
//! ```
//!
//! Controls:
//! - `a` — Adjacency matrix heat map + Fiedler bar chart
//! - `c` — Community detection results
//! - `f` — Fiedler vector detail + Cheeger gauge
//! - `r` — Effective resistance rankings
//! - `q` — Quit

mod dashboard;
mod spectral;

use crossterm::event::{self, Event, KeyCode, KeyEventKind};
use dashboard::{DisplayMode, SpectralDashboard};
use ratatui::{
    backend::CrosstermBackend,
    Terminal,
};
use spectral::{barbell, SpectralProbe};
use std::io::stdout;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // --- Graph: Barbell with two 5-cliques connected by a 3-length path ---
    let adjacency = barbell(5, 3);
    let probe = SpectralProbe::from_adjacency(adjacency);

    // --- Terminal setup ---
    crossterm::terminal::enable_raw_mode()?;
    let mut terminal = Terminal::new(CrosstermBackend::new(stdout()))?;
    crossterm::execute!(
        terminal.backend_mut(),
        crossterm::terminal::EnterAlternateScreen,
        crossterm::cursor::Hide
    )?;

    let res = run_app(&mut terminal, probe);

    // --- Teardown ---
    crossterm::execute!(
        terminal.backend_mut(),
        crossterm::terminal::LeaveAlternateScreen,
        crossterm::cursor::Show
    )?;
    crossterm::terminal::disable_raw_mode()?;

    if let Err(e) = res {
        eprintln!("Error: {}", e);
    }

    Ok(())
}

fn run_app(
    terminal: &mut Terminal<CrosstermBackend<std::io::Stdout>>,
    probe: SpectralProbe,
) -> Result<(), Box<dyn std::error::Error>> {
    let mut dashboard = SpectralDashboard::new(&probe);
    let mut should_quit = false;

    while !should_quit {
        terminal.draw(|frame| {
            frame.render_widget(&dashboard, frame.area());
        })?;

        if let Event::Key(key) = event::read()? {
            if key.kind == KeyEventKind::Press {
                match key.code {
                    KeyCode::Char('q') | KeyCode::Esc => {
                        should_quit = true;
                    }
                    KeyCode::Char('a') => {
                        dashboard.set_mode(DisplayMode::Adjacency);
                    }
                    KeyCode::Char('c') => {
                        dashboard.set_mode(DisplayMode::Communities);
                    }
                    KeyCode::Char('f') => {
                        dashboard.set_mode(DisplayMode::Fiedler);
                    }
                    KeyCode::Char('r') => {
                        dashboard.set_mode(DisplayMode::Resistance);
                    }
                    _ => {}
                }
            }
        }
    }

    Ok(())
}
