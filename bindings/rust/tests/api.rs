// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
#[test]
fn every_function_is_there() {
    let f = crimlab::jfns();
    for n in ["vodtst", "orrisk", "sntbnd", "kinidx", "selftest", "proof"] {
        assert!(f.contains(&format!("\"{n}\":")), "{n}");
    }
}

#[test]
fn every_family_is_reached() {
    // one function of each family, through the generated functions
    let r = crimlab::ntdeg(r#"{"from": ["a", "a"], "to": ["b", "c"]}"#).unwrap();
    assert!(r.starts_with(r#"{"node":["a","b","c"],"deg":[2,1,1]"#), "{r}");
    for e in [
        crimlab::cgstat("{}"),
        crimlab::bdig("{}"),
        crimlab::txcal("{}"),
        crimlab::crsev("{}"),
        crimlab::cconc("{}"),
        crimlab::clrilr("{}"),
        crimlab::lgtreg("{}"),
        crimlab::jpipe("{}"),
        crimlab::evlx("{}"),
        crimlab::cntreg("{}"),
        crimlab::calaud("{}"),
        crimlab::jmono("{}"),
        crimlab::mndla("{}"),
        crimlab::yoypx("{}"),
        crimlab::lostay("{}"),
        crimlab::hwkfit("{}"),
        crimlab::didfe("{}"),
        crimlab::svymx("{}"),
        crimlab::wcbx("{}"),
        crimlab::dmlx("{}"),
        crimlab::knxnr("{}"),
    ] {
        assert!(e.unwrap_err().0.contains("is missing"));
    }
}

#[test]
fn results() {
    let r = crimlab::orrisk(r#"{"or": 2, "rate": 0.1, "share": 0.3}"#).unwrap();
    // the last bits depend on the C library and on fused multiply-adds
    let x: f64 = r.trim_start_matches(r#"{"exposed":"#).split(',').next().unwrap().parse().unwrap();
    assert!((x - 0.14752049189933314).abs() <= 1e-12 * x, "{r}");
    let r = crimlab::jrun("dyadrt", r#"{"count": [[640, 160], [160, 40]], "pop": {"a": 800, "b": 200}}"#).unwrap();
    assert!(r.starts_with(r#"{"off":["a","b","a","b"],"vic":["a","a","b","b"]"#), "{r}");
    assert!(crimlab::selftest("{}").unwrap().contains(r#""nfail":0,"report":"""#));
}

#[test]
fn errors() {
    let er = crimlab::jrun("erltr", r#"{"lam":[7,6,6,6],"mu":1,"c":7,"days":1e78}"#).unwrap_err();
    assert_eq!(er.0, "erltr: `days` must be between 1 and 2147483647.");
    let en = crimlab::jrun("erlmap", r#"{"lbar":6,"ra":0.5,"mu":1,"tgt":0.2,"np":1e78}"#).unwrap_err();
    assert_eq!(en.0, "erlmap: `np` must be between 2 and 2147483647.");
    let e = crimlab::orrisk(r#"{"or": 2, "rate": 1, "share": 0.3}"#).unwrap_err();
    assert_eq!(e.0, "orrisk: `rate` must be one number strictly between 0 and 1.");
    assert!(crimlab::jrun("nope", "{}").unwrap_err().0.contains("no function nope"));
    assert!(crimlab::losbnd("[1").is_err());
    assert!(crimlab::jrun("cllr", "{\"same\":\0}").is_err());
}

#[test]
fn large_result() {
    // longer than the first buffer: the call is made again with room
    let v: Vec<String> = (1..20000).map(|i| (i as f64 / 7.0).to_string()).collect();
    let a = format!(r#"{{"same": [{}], "diff": [{}]}}"#, v.join(","), v.join(","));
    let r = crimlab::lrcal(&a).unwrap();
    assert!(r.len() > 1 << 16);
}
