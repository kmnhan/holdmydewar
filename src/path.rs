//! Numeric paths shared by grid sweeps and uncertainty calculations.
use anyhow::{ensure, Context, Result};
use serde::{Deserialize, Serialize};
use serde_json::{Number, Value};

#[derive(Debug, Clone, Deserialize, Serialize, PartialEq, Eq, Hash)]
#[serde(untagged)]
pub enum Selector {
    /// Object field, or unique name of a member of an array of objects.
    Key(String),
    /// Zero-based index in an array.
    Index(usize),
}

// Resolve names once. Canonical indices also expose duplicate targets.
pub(crate) fn resolve<'a>(
    mut value: &'a Value,
    path: &[Selector],
) -> Result<(Vec<Selector>, &'a Number)> {
    let mut resolved = Vec::with_capacity(path.len());
    for step in path {
        let key = match (step, value) {
            (Selector::Key(name), Value::Array(items)) => {
                let mut matches = items
                    .iter()
                    .enumerate()
                    .filter(|(_, item)| item.get("name").and_then(Value::as_str) == Some(name));
                let (i, _) = matches
                    .next()
                    .with_context(|| format!("unknown member '{name}'"))?;
                ensure!(matches.next().is_none(), "ambiguous name '{name}'");
                Selector::Index(i)
            }
            _ => step.clone(),
        };
        value = match &key {
            Selector::Index(i) => value.get(*i),
            Selector::Key(name) => value.get(name),
        }
        .with_context(|| format!("missing path step {step:?}"))?;
        resolved.push(key);
    }
    Ok((
        resolved,
        value
            .as_number()
            .context("target must be a numeric field")?,
    ))
}

/// Write to a previously resolved path. Only numbers change between cases.
pub(crate) fn set(mut dst: &mut Value, path: &[Selector], number: Number) {
    for step in path {
        dst = match step {
            Selector::Index(i) => &mut dst[*i],
            Selector::Key(k) => &mut dst[k],
        };
    }
    *dst = Value::Number(number);
}
