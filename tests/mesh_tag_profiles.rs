use ras_commander_fast_mesh::contract::capabilities;

#[test]
fn profile_documentation_matches_modes_and_effective_input_scope() {
    let docs = include_str!("../docs/profiles.md");
    assert!(docs.contains("same effective geometry features"), "{docs}");
    let capabilities = capabilities();
    let profiles = capabilities["commands"]["mesh"]["profiles"]
        .as_array()
        .unwrap();
    for (profile, mode) in [
        ("hec701-exact", "legacy_701"),
        ("hec702-exact", "legacy_702"),
        ("ras2025-exact", "face_centric"),
        ("rascmdr-7x", "face_centric"),
    ] {
        let p = profiles.iter().find(|p| p["name"] == profile).unwrap();
        let exact = profile != "rascmdr-7x";
        assert_eq!(p["official_equivalent"], exact);
        assert_eq!(p["default_for_mode"], exact);
        // The 7.0.2 CLI alias selects the 7.0.2 profile on the shared legacy engine.
        let engine_mode = if mode == "legacy_702" {
            "legacy_701"
        } else {
            mode
        };
        assert_eq!(p["mode"], engine_mode);
        let row = docs
            .lines()
            .find(|row| row.starts_with(&format!("| `{profile}` |")))
            .unwrap();
        assert!(row.contains(&format!("`{mode}`")), "{row}");
    }
}
