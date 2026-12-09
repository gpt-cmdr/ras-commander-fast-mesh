//! Mesh tags v0 (`docs/mesh-tags.md`): bracketed tags in HEC-RAS 7.x
//! breakline and refinement-region names, and the `<geometry>.fastmesh.json`
//! sidecar. Read only by the `rascmdr-7x` profile.
//!
//! A malformed tag is a [`TagError`] with a stable code; nothing falls back
//! silently. A bracket group whose first word is not a tag kind is part of
//! the user's label and is reported as an ignored bracket.

use serde::de::{MapAccess, Visitor};
use serde::{Deserialize, Deserializer};
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::fmt;

/// Schema of the sidecar and of the manifest `derivation.tags` record.
pub const TAGS_SCHEMA: &str = "fast-mesh-tags/v0";

/// Tag kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Ch,
    Hg,
    Div,
    Tri,
    Cart,
    Skip,
}

impl Kind {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Ch => "ch",
            Self::Hg => "hg",
            Self::Div => "div",
            Self::Tri => "tri",
            Self::Cart => "cart",
            Self::Skip => "skip",
        }
    }

    fn parse(word: &str) -> Option<Self> {
        Some(match word.to_ascii_lowercase().as_str() {
            "ch" => Self::Ch,
            "hg" => Self::Hg,
            "div" => Self::Div,
            "tri" => Self::Tri,
            "cart" => Self::Cart,
            "skip" => Self::Skip,
            _ => return None,
        })
    }

    fn keys(self) -> &'static [&'static str] {
        match self {
            Self::Ch => &["dl", "nt", "dt"],
            Self::Hg => &["ds", "rep", "w"],
            Self::Div => &["ds"],
            Self::Tri => &["dx", "g"],
            Self::Cart => &["dx", "dy", "rot"],
            Self::Skip => &[],
        }
    }

    fn applies_to(self, f: Feature) -> bool {
        match self {
            Self::Ch | Self::Hg | Self::Div => f == Feature::Breakline,
            Self::Tri | Self::Cart => matches!(f, Feature::RefinementRegion | Feature::Area),
            Self::Skip => matches!(f, Feature::Breakline | Feature::RefinementRegion),
        }
    }
}

/// The kind of 7.x feature a name belongs to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Feature {
    Breakline,
    RefinementRegion,
    Area,
}

impl Feature {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Breakline => "breakline",
            Self::RefinementRegion => "refinement_region",
            Self::Area => "area",
        }
    }
}

/// A parsed tag.
#[derive(Debug, Clone, PartialEq)]
pub struct Tag {
    pub kind: Kind,
    /// Channel id (`ch` only).
    pub id: Option<String>,
    /// Keys (lowercase) and values.
    pub values: BTreeMap<String, f64>,
    /// The tag text as written, brackets included.
    pub text: String,
}

impl Tag {
    pub fn get(&self, key: &str) -> Option<f64> {
        self.values.get(key).copied()
    }

    pub fn json(&self) -> Value {
        json!({"kind": self.kind.as_str(), "id": self.id, "values": self.values, "tag": self.text})
    }
}

/// A typed tag error (codes in `docs/mesh-tags.md`).
#[derive(Debug, Clone, PartialEq)]
pub struct TagError {
    pub code: &'static str,
    pub feature: String,
    pub name: String,
    pub detail: String,
}

impl TagError {
    pub fn new(code: &'static str, feature: &str, name: &str, detail: impl Into<String>) -> Self {
        Self {
            code,
            feature: feature.into(),
            name: name.into(),
            detail: detail.into(),
        }
    }
}

impl fmt::Display for TagError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{}: {} {:?}: {}",
            self.code, self.feature, self.name, self.detail
        )
    }
}

impl std::error::Error for TagError {}

/// The result of parsing one name.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Parsed {
    pub tag: Option<Tag>,
    /// Bracket groups that are label text (first word is not a kind).
    pub ignored: Vec<String>,
}

const MAX_LEN: f64 = 1e6;

fn first_word(s: &str) -> &str {
    let end = s.find([' ', '\t', ':', ']']).unwrap_or(s.len());
    &s[..end]
}

/// Parse the inside of a bracket group that starts with a kind.
fn parse_group(
    feature: Feature,
    name: &str,
    kind: Kind,
    body: &str,
    text: &str,
) -> Result<Tag, TagError> {
    let f = feature.as_str();
    let err = |code: &'static str, d: String| TagError::new(code, f, name, format!("{text}: {d}"));
    if body.contains('[') {
        return Err(err("tag-syntax", "'[' inside a tag".into()));
    }
    let body = body.trim_start_matches([' ', '\t']);
    let kw = first_word(body);
    let mut rest = &body[kw.len()..];
    let mut id = None;
    if let Some(r) = rest.strip_prefix(':') {
        let end = r.find([' ', '\t']).unwrap_or(r.len());
        let s = &r[..end];
        if s.is_empty()
            || s.len() > 16
            || !s
                .chars()
                .all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '-')
        {
            return Err(err(
                "tag-syntax",
                format!("id {s:?} must be 1 to 16 of A-Z a-z 0-9 _ -"),
            ));
        }
        if kind != Kind::Ch {
            return Err(err(
                "tag-unknown-key",
                format!("[{}] takes no id", kind.as_str()),
            ));
        }
        id = Some(s.to_string());
        rest = &r[end..];
    } else if kind == Kind::Ch {
        return Err(err(
            "tag-syntax",
            "[ch] needs a channel id, as in [ch:A]".into(),
        ));
    }
    if !rest.is_empty() && !rest.starts_with([' ', '\t']) {
        return Err(err(
            "tag-syntax",
            format!("unexpected {rest:?} after the kind"),
        ));
    }
    let mut values = BTreeMap::new();
    for tok in rest.split([' ', '\t']).filter(|t| !t.is_empty()) {
        let Some((k, v)) = tok.split_once('=') else {
            return Err(err("tag-syntax", format!("{tok:?} is not key=value")));
        };
        let k = k.to_ascii_lowercase();
        if k.is_empty() || v.is_empty() {
            return Err(err(
                "tag-syntax",
                format!("{tok:?} has an empty key or value"),
            ));
        }
        if !kind.keys().contains(&k.as_str()) {
            return Err(err(
                "tag-unknown-key",
                format!(
                    "[{}] does not take {k:?} (keys: {:?})",
                    kind.as_str(),
                    kind.keys()
                ),
            ));
        }
        let x: f64 = v
            .parse()
            .map_err(|_| err("tag-syntax", format!("{k}={v:?} is not a number")))?;
        if values.insert(k.clone(), x).is_some() {
            return Err(err("tag-duplicate-key", format!("{k} given twice")));
        }
    }
    for (k, &x) in &values {
        let bad = |d: &str| err("tag-bad-value", format!("{k}={x}: {d}"));
        let problem = match k.as_str() {
            "dl" | "dt" | "ds" | "w" | "dx" | "dy"
                if !(x.is_finite() && x > 0.0 && x <= MAX_LEN) =>
            {
                Some("a length must be finite, > 0 and <= 1e6")
            }
            "nt" if !(x.fract() == 0.0 && (1.0..=200.0).contains(&x)) => {
                Some("nt is an integer from 1 to 200")
            }
            "rep" if !(x.fract() == 0.0 && (1.0..=8.0).contains(&x)) => {
                Some("rep is an integer from 1 to 8")
            }
            "g" if !(x.is_finite() && (0.0..=2.0).contains(&x)) => Some("g is from 0 to 2"),
            "rot" if !x.is_finite() => Some("rot must be finite"),
            _ => None,
        };
        if let Some(m) = problem {
            return Err(bad(m));
        }
    }
    if values.contains_key("nt") && values.contains_key("dt") {
        return Err(err("tag-conflict", "nt and dt are exclusive".into()));
    }
    if values.contains_key("rep") != values.contains_key("w") {
        return Err(err("tag-bad-value", "rep and w go together".into()));
    }
    if !kind.applies_to(feature) {
        return Err(err(
            "tag-not-applicable",
            format!("[{}] does not apply to a {f}", kind.as_str()),
        ));
    }
    Ok(Tag {
        kind,
        id,
        values,
        text: text.to_string(),
    })
}

/// Parse a feature name. `Ok` with no tag for an untagged name.
pub fn parse_name(feature: Feature, name: &str) -> Result<Parsed, TagError> {
    parse_brackets(feature, name, name, true)
}

fn parse_brackets(
    feature: Feature,
    name: &str,
    text: &str,
    parse_tags: bool,
) -> Result<Parsed, TagError> {
    let s = text.trim();
    let mut out = Parsed::default();
    let mut i = 0;
    while let Some(off) = s[i..].find('[') {
        let start = i + off;
        let after = &s[start + 1..];
        let kind = Kind::parse(first_word(after.trim_start_matches([' ', '\t'])));
        match after.find(']') {
            None => {
                if parse_tags && kind.is_some() {
                    return Err(TagError::new(
                        "tag-syntax",
                        feature.as_str(),
                        name,
                        format!("{:?}: unclosed '['", &s[start..]),
                    ));
                }
                break;
            }
            Some(close) => {
                let text = &s[start..start + 1 + close + 1];
                let body = &after[..close];
                match kind {
                    None => out.ignored.push(text.to_string()),
                    Some(k) if parse_tags => {
                        let tag = parse_group(feature, name, k, body, text)?;
                        if out.tag.is_some() {
                            return Err(TagError::new(
                                "tag-multiple",
                                feature.as_str(),
                                name,
                                "a name carries at most one tag",
                            ));
                        }
                        out.tag = Some(tag);
                    }
                    Some(_) => {}
                }
                i = start + 1 + close + 1;
            }
        }
    }
    Ok(out)
}

/// Parse a sidecar value: exactly one tag (or `""`: untagged).
pub fn parse_tag_text(feature: Feature, name: &str, text: &str) -> Result<Option<Tag>, TagError> {
    let t = text.trim();
    if t.is_empty() {
        return Ok(None);
    }
    let p = parse_brackets(feature, name, t, true)?;
    match p.tag {
        Some(tag) if tag.text.len() == t.len() => Ok(Some(tag)),
        _ => Err(TagError::new(
            "tag-syntax",
            feature.as_str(),
            name,
            format!("sidecar value {t:?} must be exactly one tag"),
        )),
    }
}

/// The sidecar `<geometry>.fastmesh.json`, values parsed.
#[derive(Debug, Clone, Default)]
pub struct Sidecar {
    pub breaklines: BTreeMap<String, Option<Tag>>,
    pub refinement_regions: BTreeMap<String, Option<Tag>>,
    pub areas: BTreeMap<String, Option<Tag>>,
    /// File path and SHA-256 for the manifest.
    pub record: Value,
}

impl Sidecar {
    pub fn get(&self, feature: Feature, name: &str) -> Option<&Option<Tag>> {
        let m = match feature {
            Feature::Breakline => &self.breaklines,
            Feature::RefinementRegion => &self.refinement_regions,
            Feature::Area => &self.areas,
        };
        m.get(name.trim())
    }

    /// Every (feature, name) the sidecar names.
    pub fn names(&self) -> Vec<(Feature, String)> {
        let mut v = Vec::new();
        for (f, m) in [
            (Feature::Breakline, &self.breaklines),
            (Feature::RefinementRegion, &self.refinement_regions),
            (Feature::Area, &self.areas),
        ] {
            v.extend(m.keys().map(|k| (f, k.clone())));
        }
        v
    }
}

// Collect entries directly from JSON so duplicate keys survive validation.
#[derive(Default)]
struct Section(Vec<(String, String)>);

impl<'de> Deserialize<'de> for Section {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        struct SectionVisitor;

        impl<'de> Visitor<'de> for SectionVisitor {
            type Value = Section;

            fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                f.write_str("an object mapping feature names to tag strings")
            }

            fn visit_map<M: MapAccess<'de>>(self, mut map: M) -> Result<Section, M::Error> {
                let mut entries = Vec::new();
                while let Some(pair) = map.next_entry()? {
                    entries.push(pair);
                }
                Ok(Section(entries))
            }
        }

        deserializer.deserialize_map(SectionVisitor)
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct SidecarInput {
    schema: String,
    #[serde(default)]
    breaklines: Section,
    #[serde(default)]
    refinement_regions: Section,
    #[serde(default)]
    areas: Section,
}

/// Parse sidecar JSON text.
pub fn parse_sidecar(text: &str, record: Value) -> Result<Sidecar, TagError> {
    let err = |d: String| TagError::new("sidecar-schema", "sidecar", "", d);
    if !text.trim_start().starts_with('{') {
        return Err(err("expected an object at the root of the sidecar".into()));
    }
    let input: SidecarInput = serde_json::from_str(text).map_err(|e| err(e.to_string()))?;
    if input.schema != TAGS_SCHEMA {
        return Err(err(format!(
            "schema {:?}, expected {TAGS_SCHEMA:?}",
            input.schema
        )));
    }
    let section = |key: &str, feature: Feature, entries: Section| {
        let mut names = BTreeMap::new();
        for (name, tag) in &entries.0 {
            if let Some((first, _)) = names.insert(name.trim(), (name, tag)) {
                return Err(TagError::new(
                    "sidecar-duplicate-name",
                    key,
                    name.trim(),
                    format!("feature keys {first:?} and {name:?} match after trimming"),
                ));
            }
        }
        names
            .into_iter()
            .map(|(key, (name, tag))| Ok((key.to_string(), parse_tag_text(feature, name, tag)?)))
            .collect()
    };
    Ok(Sidecar {
        breaklines: section("breaklines", Feature::Breakline, input.breaklines)?,
        refinement_regions: section(
            "refinement_regions",
            Feature::RefinementRegion,
            input.refinement_regions,
        )?,
        areas: section("areas", Feature::Area, input.areas)?,
        record,
    })
}

/// The effective tag of a feature: the sidecar entry if any, else the name.
pub struct Effective {
    pub tag: Option<Tag>,
    pub source: &'static str,
    pub ignored: Vec<String>,
}

pub fn effective(
    feature: Feature,
    name: &str,
    sidecar: Option<&Sidecar>,
) -> Result<Effective, TagError> {
    let entry = sidecar.and_then(|s| s.get(feature, name));
    let parsed = if feature == Feature::Area {
        Parsed::default()
    } else {
        parse_brackets(feature, name, name, entry.is_none())?
    };
    if let Some(entry) = entry {
        return Ok(Effective {
            tag: entry.clone(),
            source: "sidecar",
            ignored: parsed.ignored,
        });
    }
    Ok(Effective {
        tag: parsed.tag,
        source: "name",
        ignored: parsed.ignored,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bl(name: &str) -> Result<Parsed, TagError> {
        parse_name(Feature::Breakline, name)
    }
    fn code(r: Result<Parsed, TagError>) -> &'static str {
        r.unwrap_err().code
    }

    #[test]
    fn parses_channel_with_label_and_ignored_bracket() {
        let p = bl("  North bank [old] [CH:A1 dl=25 NT=6]  ").unwrap();
        let t = p.tag.unwrap();
        assert_eq!(t.kind, Kind::Ch);
        assert_eq!(t.id.as_deref(), Some("A1"));
        assert_eq!(t.get("dl"), Some(25.0));
        assert_eq!(t.get("nt"), Some(6.0));
        assert_eq!(t.text, "[CH:A1 dl=25 NT=6]");
        assert_eq!(p.ignored, vec!["[old]".to_string()]);
    }

    #[test]
    fn untagged_and_label_brackets() {
        assert_eq!(bl("Road 1").unwrap(), Parsed::default());
        let p = bl("Levee [2019 survey]").unwrap();
        assert!(p.tag.is_none());
        assert_eq!(p.ignored, vec!["[2019 survey]"]);
        // An unclosed bracket that is not a tag is label text.
        assert!(bl("weird [label").unwrap().tag.is_none());
    }

    #[test]
    fn all_kinds() {
        assert_eq!(
            bl("[hg ds=20 rep=2 w=5]").unwrap().tag.unwrap().get("rep"),
            Some(2.0)
        );
        assert_eq!(bl("[div ds=50]").unwrap().tag.unwrap().kind, Kind::Div);
        assert_eq!(bl("[skip]").unwrap().tag.unwrap().kind, Kind::Skip);
        let r = parse_name(Feature::RefinementRegion, "Town [cart dx=40 dy=25 rot=-15]").unwrap();
        assert_eq!(r.tag.unwrap().get("rot"), Some(-15.0));
        let r = parse_name(Feature::RefinementRegion, "[tri dx=25 g=0.2]").unwrap();
        assert_eq!(r.tag.unwrap().get("g"), Some(0.2));
    }

    #[test]
    fn malformed_tags_are_typed_errors() {
        assert_eq!(code(bl("[ch:A dl=25")), "tag-syntax");
        assert_eq!(code(bl("[ch dl=25]")), "tag-syntax");
        assert_eq!(code(bl("[ch: dl=25]")), "tag-syntax");
        assert_eq!(code(bl("[ch:A/B]")), "tag-syntax");
        assert_eq!(code(bl("[ch:AAAAAAAAAAAAAAAAA]")), "tag-syntax");
        assert_eq!(code(bl("[ch:A dl]")), "tag-syntax");
        assert_eq!(code(bl("[ch:A dl=]")), "tag-syntax");
        assert_eq!(code(bl("[ch:A dl=abc]")), "tag-syntax");
        assert_eq!(code(bl("[hg ds=2 [x]]")), "tag-syntax");
        // "hgds=2" is not a kind: label text, not an error.
        assert!(bl("[hgds=2]").unwrap().tag.is_none());
        assert_eq!(code(bl("[ch:A nt=4 dx=3]")), "tag-unknown-key");
        assert_eq!(code(bl("[hg:A ds=3]")), "tag-unknown-key");
        assert_eq!(code(bl("[ch:A dl=1 dl=2]")), "tag-duplicate-key");
        assert_eq!(code(bl("[ch:A dl=-1]")), "tag-bad-value");
        assert_eq!(code(bl("[ch:A dl=inf]")), "tag-bad-value");
        assert_eq!(code(bl("[ch:A nt=2.5]")), "tag-bad-value");
        assert_eq!(code(bl("[ch:A nt=0]")), "tag-bad-value");
        assert_eq!(code(bl("[hg rep=2]")), "tag-bad-value");
        assert_eq!(code(bl("[hg rep=9 w=1]")), "tag-bad-value");
        assert_eq!(code(bl("[ch:A nt=4 dt=10]")), "tag-conflict");
        assert_eq!(code(bl("[hg] [div]")), "tag-multiple");
        assert_eq!(code(bl("[tri dx=10]")), "tag-not-applicable");
        assert_eq!(
            parse_name(Feature::RefinementRegion, "[ch:A]")
                .unwrap_err()
                .code,
            "tag-not-applicable"
        );
        assert_eq!(
            parse_name(Feature::RefinementRegion, "[tri g=3]")
                .unwrap_err()
                .code,
            "tag-bad-value"
        );
    }

    #[test]
    fn sidecar_overrides_and_errors() {
        let sc = parse_sidecar(
            r#"{"schema":"fast-mesh-tags/v0","breaklines":{"Road 1":"[hg ds=20]","B [ch:A]":""},
                "areas":{"2D Interior Area":"[tri dx=60]"}}"#,
            Value::Null,
        )
        .unwrap();
        let e = effective(Feature::Breakline, "Road 1", Some(&sc)).unwrap();
        assert_eq!((e.source, e.tag.unwrap().kind), ("sidecar", Kind::Hg));
        let e = effective(Feature::Breakline, "B [ch:A]", Some(&sc)).unwrap();
        assert!(e.tag.is_none());
        let e = effective(Feature::Area, "2D Interior Area", Some(&sc)).unwrap();
        assert_eq!(e.tag.unwrap().kind, Kind::Tri);
        let e = effective(Feature::Breakline, "Other [div]", Some(&sc)).unwrap();
        assert_eq!((e.source, e.tag.unwrap().kind), ("name", Kind::Div));
        for bad in [
            r#"{"schema":"x"}"#,
            r#"{"schema":"fast-mesh-tags/v0","lines":{}}"#,
            r#"{"schema":"fast-mesh-tags/v0","breaklines":{"a":3}}"#,
            r#"not json"#,
        ] {
            assert_eq!(
                parse_sidecar(bad, Value::Null).unwrap_err().code,
                "sidecar-schema",
                "{bad}"
            );
        }
        let e = parse_sidecar(
            r#"{"schema":"fast-mesh-tags/v0","breaklines":{"a":"label [hg]"}}"#,
            Value::Null,
        )
        .unwrap_err();
        assert_eq!(e.code, "tag-syntax");
        let e = parse_sidecar(
            r#"{"schema":"fast-mesh-tags/v0","areas":{"a":"[hg]"}}"#,
            Value::Null,
        )
        .unwrap_err();
        assert_eq!(e.code, "tag-not-applicable");
    }
}
