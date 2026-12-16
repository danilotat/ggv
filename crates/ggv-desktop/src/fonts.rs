//! The interface's type, as Spindle sets it: Inter (Regular; Medium for emphasis; SemiBold for
//! titles and the small uppercase labels of details windows), with Noto Sans Regular behind it
//! for what Inter lacks, then egui's emoji fonts. JetBrains Mono is the monospace font (ruler,
//! coordinates, values, key names), with egui's Hack behind it. All bundled, OFL-1.1 (see
//! `fonts/OFL-*.txt`), so the app looks the same on every system.
//!
//! Inter's digits are proportional ("1" is narrower than "0") and egui can't switch on tabular
//! figures, so numbers meant to line up in columns use the monospace font.
//!
//! Text sizes are a step up from egui's defaults, which read small next to the desktop's own.

use eframe::egui::{self, FontData, FontDefinitions, FontFamily, FontId, TextStyle};

const INTER: &[u8] = include_bytes!("../fonts/Inter-Regular.ttf");
const INTER_MEDIUM: &[u8] = include_bytes!("../fonts/Inter-Medium.ttf");
const INTER_SEMIBOLD: &[u8] = include_bytes!("../fonts/Inter-SemiBold.ttf");
const JETBRAINS_MONO: &[u8] = include_bytes!("../fonts/JetBrainsMono-Regular.ttf");
const NOTO_SANS: &[u8] = include_bytes!("../fonts/NotoSans-Regular.ttf");

/// Inter Medium: emphasis (a menu's position line, a toast).
pub fn medium() -> FontFamily {
    FontFamily::Name("medium".into())
}

/// Inter SemiBold: titles (track headers, windows) and small uppercase labels.
pub fn semibold() -> FontFamily {
    FontFamily::Name("semibold".into())
}

/// Space added between letters of small uppercase labels, per point of size (Spindle's
/// 0.04em).
pub const CAPS_TRACKING: f32 = 0.04;

/// Popups (tool and details windows) and menus: a step smaller than the rest of the interface,
/// as Spindle sets them. What tracks draw has its own sizes and stays as it is.
pub fn compact(style: &mut egui::Style) {
    for (text, size) in [(TextStyle::Small, 10.5), (TextStyle::Body, 13.0), (TextStyle::Button, 13.0), (TextStyle::Heading, 17.0), (TextStyle::Monospace, 12.0)] {
        if let Some(font) = style.text_styles.get_mut(&text) {
            font.size = size;
        }
    }
}

/// A menu's style: egui's, with [`compact`] text. Submenus take their menu's.
pub fn menu_style(style: &mut egui::Style) {
    egui::containers::menu::menu_style(style);
    compact(style);
}

/// The config every menu opens with (see [`menu_style`]).
pub fn menu_config() -> egui::containers::menu::MenuConfig {
    egui::containers::menu::MenuConfig::new().style(menu_style)
}

pub fn install(ctx: &egui::Context) {
    let mut fonts = FontDefinitions::default();
    for (name, bytes) in [
        ("Inter-Regular", INTER),
        ("Inter-Medium", INTER_MEDIUM),
        ("Inter-SemiBold", INTER_SEMIBOLD),
        ("JetBrainsMono-Regular", JETBRAINS_MONO),
        ("NotoSans-Regular", NOTO_SANS),
    ] {
        fonts.font_data.insert(name.into(), FontData::from_static(bytes).into());
    }
    let proportional = fonts.families.entry(FontFamily::Proportional).or_default();
    proportional.splice(0..0, ["Inter-Regular".to_owned(), "NotoSans-Regular".to_owned()]);
    let proportional = proportional.clone();
    for (family, face) in [(medium(), "Inter-Medium"), (semibold(), "Inter-SemiBold")] {
        let mut list = vec![face.to_owned()];
        list.extend(proportional.iter().cloned());
        fonts.families.insert(family, list);
    }
    fonts.families.entry(FontFamily::Monospace).or_default().insert(0, "JetBrainsMono-Regular".to_owned());
    ctx.set_fonts(fonts);

    // Both themes: switching between light and dark swaps whole styles.
    ctx.all_styles_mut(|style| {
        use FontFamily::{Monospace, Proportional};
        style.text_styles = [
            (TextStyle::Small, FontId::new(11.0, Proportional)),
            (TextStyle::Body, FontId::new(14.0, Proportional)),
            (TextStyle::Button, FontId::new(14.0, Proportional)),
            (TextStyle::Heading, FontId::new(19.0, Proportional)),
            (TextStyle::Monospace, FontId::new(13.0, Monospace)),
        ]
        .into();
    });
}
