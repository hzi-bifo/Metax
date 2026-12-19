//! The taxonomy field of a reference header: tokens `prefix:value` separated by `;`, at most one
//! per rank and in any order, since each prefix names its rank. A value is an NCBI taxid, or, in a
//! database built with `metax index --no-taxdmp`, a catalogue label ([`super::labels`]).

use anyhow::{anyhow, bail, Result};

/// The rank prefixes, most specific first: strain, species, genus, family, order, class, phylum,
/// kingdom and domain.
pub const PREFIXES: [char; 9] = ['t', 's', 'g', 'f', 'o', 'c', 'p', 'k', 'd'];

/// The rank that each prefix of [`PREFIXES`] names, as a taxonomy without a dump ranks its taxa.
const RANKS: [&str; 9] = [
    "strain", "species", "genus", "family", "order", "class", "phylum", "kingdom", "domain",
];

/// The rank that `prefix` names.
pub fn rank_name(prefix: char) -> Option<&'static str> {
    PREFIXES
        .iter()
        .position(|&known| known == prefix)
        .map(|index| RANKS[index])
}

/// The values of a taxonomy field by rank, in the order of [`PREFIXES`].
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct FieldTokens<'a>([Option<&'a str>; PREFIXES.len()]);

impl<'a> FieldTokens<'a> {
    /// The tokens of `field`. Each rank occurs at most once and a strain only beside its species;
    /// the values are not checked.
    pub fn parse(field: &'a str) -> Result<Self> {
        let mut values = [None; PREFIXES.len()];
        for token in field.split(';') {
            if token.is_empty() {
                bail!("empty taxonomy token in '{field}'");
            }
            let (prefix, value) = token
                .split_once(':')
                .ok_or_else(|| anyhow!("taxonomy token '{token}' is missing ':'"))?;
            let mut chars = prefix.chars();
            let rank = chars
                .next()
                .ok_or_else(|| anyhow!("empty taxonomy prefix in '{token}'"))?;
            let index = PREFIXES
                .iter()
                .position(|&known| known == rank)
                .filter(|_| chars.next().is_none())
                .ok_or_else(|| anyhow!("unsupported taxonomy prefix '{prefix}' in '{field}'"))?;
            if values[index].replace(value).is_some() {
                bail!("duplicate taxonomy prefix '{rank}' in '{field}'");
            }
        }
        if values[0].is_some() && values[1].is_none() {
            bail!("taxonomy field '{field}' has a strain (t:) but no species (s:)");
        }
        Ok(Self(values))
    }

    /// `(prefix, value)` of each token, most specific first.
    pub fn iter(self) -> impl Iterator<Item = (char, &'a str)> {
        PREFIXES
            .into_iter()
            .zip(self.0)
            .filter_map(|(prefix, value)| value.map(|value| (prefix, value)))
    }

    /// The value of the strain, when given.
    pub fn strain(&self) -> Option<&'a str> {
        self.0[0]
    }

    /// The token a reference is reported at: its species, else the most specific rank given above
    /// it. A parsed field always has one, as a strain needs its species.
    pub fn terminal(&self) -> (char, &'a str) {
        self.iter()
            .find(|&(prefix, _)| prefix != 't')
            .expect("a parsed taxonomy field holds a token at species rank or above")
    }
}

/// The taxids of a field of NCBI taxids: the strain's, when given, and the terminal one
/// ([`FieldTokens::terminal`]) with its prefix.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct FieldTaxids {
    pub strain: Option<u32>,
    pub terminal: u32,
    pub terminal_prefix: char,
}

impl FieldTaxids {
    /// The taxids of `field`; every value must be a taxid.
    pub fn parse(field: &str) -> Result<Self> {
        let tokens = FieldTokens::parse(field)?;
        for (_, value) in tokens.iter() {
            taxid(value)?;
        }
        let (terminal_prefix, terminal) = tokens.terminal();
        Ok(Self {
            strain: tokens.strain().map(taxid).transpose()?,
            terminal: taxid(terminal)?,
            terminal_prefix,
        })
    }
}

/// The NCBI taxid `value` names: a positive integer.
fn taxid(value: &str) -> Result<u32> {
    let taxid: u32 = value.parse().map_err(|_| {
        anyhow!(
            "taxid '{value}' is not an unsigned integer (a database of catalogue labels in place of NCBI taxids is built with `metax index --no-taxdmp`)"
        )
    })?;
    if taxid == 0 {
        bail!("taxid must be greater than zero");
    }
    Ok(taxid)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tokens_are_read_by_rank_in_any_order() {
        let tokens = FieldTokens::parse("d:Bacteria;p:Firmicutes;g:GGB9602;s:SGB15091").unwrap();
        assert_eq!(
            tokens,
            FieldTokens::parse("s:SGB15091;g:GGB9602;p:Firmicutes;d:Bacteria").unwrap()
        );
        assert_eq!(tokens.terminal(), ('s', "SGB15091"));
        assert_eq!(tokens.strain(), None);
        assert_eq!(
            tokens.iter().collect::<Vec<_>>(),
            [
                ('s', "SGB15091"),
                ('g', "GGB9602"),
                ('p', "Firmicutes"),
                ('d', "Bacteria")
            ]
        );
        assert_eq!(
            FieldTokens::parse("g:7;f:5").unwrap().terminal(),
            ('g', "7")
        );
        assert_eq!(FieldTokens::parse("d:2").unwrap().terminal(), ('d', "2"));
    }

    #[test]
    fn malformed_fields_are_rejected() {
        for (field, message) in [
            ("", "empty taxonomy token"),
            ("s:1;", "empty taxonomy token"),
            ("s1", "missing ':'"),
            (":1", "empty taxonomy prefix"),
            ("x:1", "unsupported taxonomy prefix 'x'"),
            ("sp:1", "unsupported taxonomy prefix 'sp'"),
            ("s:1;s:2", "duplicate taxonomy prefix 's'"),
            ("t:1;g:2", "has a strain (t:) but no species (s:)"),
        ] {
            let error = FieldTokens::parse(field).unwrap_err().to_string();
            assert!(error.contains(message), "{field}: {error}");
        }
    }

    #[test]
    fn taxid_fields_need_positive_integers() {
        assert_eq!(
            FieldTaxids::parse("t:10;s:20").unwrap(),
            FieldTaxids {
                strain: Some(10),
                terminal: 20,
                terminal_prefix: 's'
            }
        );
        assert_eq!(FieldTaxids::parse("d:2").unwrap().terminal_prefix, 'd');
        assert!(FieldTaxids::parse("s:0").is_err());
        assert!(FieldTaxids::parse("s:20;g:x").is_err());
        let error = FieldTaxids::parse("s:SGB1").unwrap_err().to_string();
        assert!(error.contains("--no-taxdmp"), "{error}");
        assert_eq!(rank_name('d'), Some("domain"));
        assert_eq!(rank_name('k'), Some("kingdom"));
        assert_eq!(rank_name('x'), None);
    }
}
