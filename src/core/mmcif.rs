use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{self, BufRead, BufReader};

#[derive(Debug)]
pub struct MmcifParser {
    /// Stores data categories as key-value pairs
    categories: HashMap<String, Category>,
    /// Categories built from single-value items rather than a loop
    single_value_categories: HashSet<String>,
}

#[derive(Debug)]
pub struct Category {
    /// Column names for this category
    pub headers: Vec<String>,
    /// Rows of data, where each row is a vector of values
    pub rows: Vec<Vec<String>>,
}

impl Default for MmcifParser {
    fn default() -> Self {
        Self::new()
    }
}

impl MmcifParser {
    pub fn new() -> Self {
        Self {
            categories: HashMap::new(),
            single_value_categories: HashSet::new(),
        }
    }

    /// Parse an mmCIF file from a given path
    pub fn parse_file(&mut self, path: &str) -> io::Result<()> {
        let file = File::open(path)?;
        let reader = BufReader::new(file);
        self.parse_reader(reader)
    }

    /// Reads the first data block of a CIF file.
    ///
    /// The file is read as the CIF syntax defines it: a stream of tags and
    /// values separated by white space, in which a value may be a bare word,
    /// a quoted string (`'...'` or `"..."`, closed by a quote that is followed
    /// by white space) or a text field (lines between two lines starting with
    /// `;`), and `#` starts a comment. Values of a loop may be spread over
    /// lines in any way. Values are stored without their quotes; a text field
    /// keeps its line breaks.
    ///
    /// Data blocks after the first, and save frames, are skipped.
    pub fn parse_reader<R: BufRead>(&mut self, reader: R) -> io::Result<()> {
        let mut state = ReadState::default();
        // A semicolon-delimited text field being collected.
        let mut text_field: Option<String> = None;

        for line in reader.lines() {
            let line = line?;
            let mut rest: &str = &line;

            if let Some(text) = text_field.as_mut() {
                if let Some(after) = line.strip_prefix(';') {
                    // The line break before the closing ';' is not part of the text.
                    let value = text_field.take().unwrap_or_default();
                    self.accept(&mut state, Token::Value(value));
                    rest = after;
                } else {
                    text.push('\n');
                    text.push_str(&line);
                    continue;
                }
            } else if let Some(first_line) = line.strip_prefix(';') {
                text_field = Some(first_line.to_string());
                continue;
            }

            while let Some((token, remainder)) = next_token(rest) {
                rest = remainder;
                self.accept(&mut state, token);
                if state.finished {
                    return Ok(());
                }
            }
        }

        // A text field left open at the end of the file.
        if let Some(value) = text_field.take() {
            self.accept(&mut state, Token::Value(value));
        }
        self.finish_loop(&mut state);
        Ok(())
    }

    /// Takes the next token of the file.
    fn accept(&mut self, state: &mut ReadState, token: Token) {
        match token {
            Token::Value(value) => {
                if state.in_save_frame {
                    return;
                }
                if let Some((category, field)) = state.pending_item.take() {
                    self.set_item(&category, &field, value);
                } else if state.in_loop && !state.loop_headers.is_empty() {
                    state.loop_row.push(value);
                    if state.loop_row.len() == state.loop_headers.len() {
                        state.loop_rows.push(std::mem::take(&mut state.loop_row));
                    }
                }
                // A value with nothing to belong to is dropped.
            }
            Token::Tag(category, field) => {
                if state.in_save_frame {
                    return;
                }
                state.pending_item = None; // the previous tag had no value
                if state.in_loop && state.loop_rows.is_empty() && state.loop_row.is_empty() {
                    // Still reading the column names of this loop.
                    if state.loop_headers.is_empty() {
                        state.loop_category = category;
                    }
                    state.loop_headers.push(field);
                } else {
                    // A tag after a loop's values ends the loop.
                    self.finish_loop(state);
                    state.pending_item = Some((category, field));
                }
            }
            Token::Loop => {
                self.finish_loop(state);
                state.pending_item = None;
                state.in_loop = !state.in_save_frame;
            }
            Token::Data => {
                self.finish_loop(state);
                state.pending_item = None;
                if state.seen_data_block {
                    state.finished = true; // only the first data block is read
                }
                state.seen_data_block = true;
            }
            Token::Save(opens) => {
                self.finish_loop(state);
                state.pending_item = None;
                state.in_save_frame = opens;
            }
            Token::Other => {
                self.finish_loop(state);
                state.pending_item = None;
            }
        }
    }

    /// Stores the loop that was being read, if any.
    fn finish_loop(&mut self, state: &mut ReadState) {
        if !state.in_loop {
            return;
        }
        state.in_loop = false;
        state.loop_row.clear(); // an incomplete last row is dropped
        let headers = std::mem::take(&mut state.loop_headers);
        let rows = std::mem::take(&mut state.loop_rows);
        let category = std::mem::take(&mut state.loop_category);
        if headers.is_empty() || self.categories.contains_key(&category) {
            return; // the first table of a category is kept
        }
        self.categories.insert(category, Category { headers, rows });
    }

    /// Stores one single-value item, collecting a category's items into one row.
    fn set_item(&mut self, category_name: &str, field: &str, value: String) {
        if !self.single_value_categories.contains(category_name)
            && self.categories.contains_key(category_name)
        {
            return; // A loop of this category was read; leave it untouched.
        }
        self.single_value_categories
            .insert(category_name.to_string());
        let category = self
            .categories
            .entry(category_name.to_string())
            .or_insert_with(|| Category {
                headers: Vec::new(),
                rows: vec![Vec::new()],
            });
        match category.headers.iter().position(|name| name == field) {
            Some(index) => category.rows[0][index] = value,
            None => {
                category.headers.push(field.to_string());
                category.rows[0].push(value);
            }
        }
    }

    /// Get a reference to a category by name
    pub fn get_category(&self, name: &str) -> Option<&Category> {
        self.categories.get(name)
    }

    /// Names of the categories that were read, in alphabetical order.
    pub fn category_names(&self) -> Vec<&str> {
        let mut names: Vec<&str> = self.categories.keys().map(String::as_str).collect();
        names.sort_unstable();
        names
    }
}

/// What the reader is in the middle of.
#[derive(Default)]
struct ReadState {
    /// A tag whose value has not been read yet.
    pending_item: Option<(String, String)>,
    in_loop: bool,
    loop_category: String,
    loop_headers: Vec<String>,
    loop_rows: Vec<Vec<String>>,
    loop_row: Vec<String>,
    in_save_frame: bool,
    seen_data_block: bool,
    finished: bool,
}

/// One token of a CIF file.
enum Token {
    /// `_category.field`, split at the first dot. A tag without a dot has an
    /// empty category.
    Tag(String, String),
    /// A value, without quotes.
    Value(String),
    /// `loop_`
    Loop,
    /// `data_<name>`
    Data,
    /// `save_<name>` (true) opens a save frame, `save_` (false) closes it.
    Save(bool),
    /// `global_` or `stop_`
    Other,
}

fn is_cif_space(c: char) -> bool {
    c == ' ' || c == '\t' || c == '\r' || c == '\n'
}

/// Takes the next token from the rest of a line, outside text fields.
/// Returns the token and what follows it; `None` at the end of the line or at
/// a comment.
fn next_token(text: &str) -> Option<(Token, &str)> {
    let text = text.trim_start_matches(is_cif_space);
    let first = text.chars().next()?;
    if first == '#' {
        return None;
    }

    if first == '\'' || first == '"' {
        // The closing quote is the first one followed by white space or the
        // end of the line, so `'it's'` is the value `it's`.
        let body = &text[1..];
        let mut search = 0;
        while let Some(found) = body[search..].find(first) {
            let end = search + found;
            let after = &body[end + 1..];
            if after.chars().next().is_none_or(is_cif_space) {
                return Some((Token::Value(body[..end].to_string()), after));
            }
            search = end + 1;
        }
        // No closing quote: the rest of the line is the value.
        return Some((Token::Value(body.to_string()), ""));
    }

    let end = text.find(is_cif_space).unwrap_or(text.len());
    let (word, rest) = text.split_at(end);
    let token = if let Some(name) = word.strip_prefix('_') {
        match name.split_once('.') {
            Some((category, field)) => Token::Tag(category.to_string(), field.to_string()),
            None => Token::Tag(String::new(), name.to_string()),
        }
    } else if has_prefix(word, "data_") {
        Token::Data
    } else if word.eq_ignore_ascii_case("loop_") {
        Token::Loop
    } else if has_prefix(word, "save_") {
        Token::Save(word.len() > "save_".len())
    } else if word.eq_ignore_ascii_case("global_") || word.eq_ignore_ascii_case("stop_") {
        Token::Other
    } else {
        Token::Value(word.to_string())
    };
    Some((token, rest))
}

/// Whether `word` starts with `prefix`, ignoring ASCII case.
fn has_prefix(word: &str, prefix: &str) -> bool {
    word.len() >= prefix.len()
        && word.is_char_boundary(prefix.len())
        && word[..prefix.len()].eq_ignore_ascii_case(prefix)
}

impl Category {
    /// Get a column of data by header name
    pub fn get_column(&self, header: &str) -> Option<Vec<&str>> {
        let index = self.headers.iter().position(|h| h == header)?;
        Some(
            self.rows
                .iter()
                .filter_map(|row| row.get(index).map(|s| s.as_str()))
                .collect(),
        )
    }

    /// Get a row as a map of header name to value
    pub fn get_row(&self, index: usize) -> Option<HashMap<&str, &str>> {
        self.rows.get(index).map(|row| {
            self.headers
                .iter()
                .enumerate()
                .filter_map(|(i, h)| row.get(i).map(|v| (h.as_str(), v.as_str())))
                .collect()
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn test_parse_simple_mmcif() {
        let data = r#"data_test
_entry.id 1ABC
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
ATOM 1 C
ATOM 2 N
"#;

        let mut parser = MmcifParser::new();
        parser.parse_reader(Cursor::new(data)).unwrap();

        let atom_site = parser.get_category("atom_site").unwrap();
        assert_eq!(atom_site.headers.len(), 3);
        assert_eq!(atom_site.rows.len(), 2);
        assert_eq!(
            atom_site.get_column("group_PDB").unwrap(),
            vec!["ATOM", "ATOM"]
        );
    }

    #[test]
    fn test_parse_quoted_values() {
        let data = r#"_citation.title "Some quoted title with spaces"
loop_
_entity.type
_entity.description
"polymer" "First chain"
"non-polymer" "Second chain""#;

        let mut parser = MmcifParser::new();
        parser.parse_reader(Cursor::new(data)).unwrap();

        let entity = parser.get_category("entity").unwrap();
        assert_eq!(entity.rows.len(), 2);
        assert_eq!(
            entity.get_column("type").unwrap(),
            vec!["polymer", "non-polymer"]
        );
    }
    fn read(data: &str) -> MmcifParser {
        let mut parser = MmcifParser::new();
        parser.parse_reader(Cursor::new(data)).unwrap();
        parser
    }

    fn item(parser: &MmcifParser, category: &str, field: &str) -> String {
        parser.get_category(category).unwrap().get_row(0).unwrap()[field].to_string()
    }

    // The expected values below are what gemmi 0.7.5 reads from the same text.

    #[test]
    fn quoted_values() {
        let parser = read(
            "data_t\n_a.single 'P 21 21 21'\n_a.double \"a b\"\n_a.inner 'it's'\n\
             _a.doubled 'it''s'\n_a.mixed \"O5'\"\n_a.empty ''\n_a.unknown ?\n_a.hash 'a # b'\n",
        );
        assert_eq!(item(&parser, "a", "single"), "P 21 21 21");
        assert_eq!(item(&parser, "a", "double"), "a b");
        assert_eq!(item(&parser, "a", "inner"), "it's");
        assert_eq!(item(&parser, "a", "doubled"), "it''s");
        assert_eq!(item(&parser, "a", "mixed"), "O5'");
        assert_eq!(item(&parser, "a", "empty"), "");
        assert_eq!(item(&parser, "a", "unknown"), "?");
        assert_eq!(item(&parser, "a", "hash"), "a # b");
    }

    #[test]
    fn text_fields_keep_their_lines() {
        let parser = read("data_t\n_a.x\n;line1\n line2\n;\n_a.y\n;\nsecond\n;\n_a.z after\n");
        assert_eq!(item(&parser, "a", "x"), "line1\n line2");
        assert_eq!(item(&parser, "a", "y"), "\nsecond");
        assert_eq!(item(&parser, "a", "z"), "after");
    }

    #[test]
    fn comments_are_skipped() {
        let parser = read("# header\ndata_t\n_a.x 1 # trailing\n#_a.y 2\n_a.z 3#4\n");
        let category = parser.get_category("a").unwrap();
        assert_eq!(category.headers, ["x", "z"]);
        assert_eq!(item(&parser, "a", "x"), "1");
        assert_eq!(item(&parser, "a", "z"), "3#4");
    }

    #[test]
    fn loop_values_may_be_laid_out_in_any_way() {
        let parser = read(
            "data_t\nloop_ _b.k _b.v\n1 'x y' 2\n;multi\nline\n;\n3\n.\n4 \"q\" 5 'single quoted'\n_c.after 1\n",
        );
        let b = parser.get_category("b").unwrap();
        assert_eq!(b.headers, ["k", "v"]);
        assert_eq!(b.get_column("k").unwrap(), ["1", "2", "3", "4", "5"]);
        assert_eq!(
            b.get_column("v").unwrap(),
            ["x y", "multi\nline", ".", "q", "single quoted"]
        );
        assert_eq!(item(&parser, "c", "after"), "1");
    }

    #[test]
    fn a_text_field_may_be_followed_by_values_on_its_closing_line() {
        let parser = read("data_t\nloop_\n_b.k\n_b.v\n_b.w\n1\n;text\n; last\n2 b c\n");
        let b = parser.get_category("b").unwrap();
        assert_eq!(b.rows, [["1", "text", "last"], ["2", "b", "c"]]);
    }

    #[test]
    fn only_the_first_data_block_is_read_and_save_frames_are_skipped() {
        let parser = read(
            "data_one\n_a.x 1\nloop_\n_b.k\n1\n2\nsave_frame\n_a.x 9\nloop_\n_b.k\n9\nsave_\n_a.y 2\n\
             data_two\n_a.x 3\nloop_\n_b.k\n3\n",
        );
        assert_eq!(item(&parser, "a", "x"), "1");
        assert_eq!(item(&parser, "a", "y"), "2");
        assert_eq!(
            parser.get_category("b").unwrap().get_column("k").unwrap(),
            ["1", "2"]
        );
        assert_eq!(parser.category_names(), ["a", "b"]);
    }

    #[test]
    fn keywords_are_case_insensitive_and_odd_input_does_not_fail() {
        // LOOP_ in capitals, Windows line ends, a tag without a value, a tag
        // without a dot, an unclosed quote, an incomplete last row, an
        // unclosed text field.
        let parser = read(
            "DATA_T\r\n_a.novalue\r\n_a.x 1\r\nLOOP_\r\n_b.k\r\n_b.v\r\n1 2\r\n3\r\n_plain 5\r\n\
             _a.open 'no end\r\n_a.text\r\n;never closed\r\n",
        );
        assert_eq!(item(&parser, "a", "x"), "1");
        assert_eq!(item(&parser, "a", "open"), "no end");
        assert_eq!(item(&parser, "a", "text"), "never closed");
        assert_eq!(item(&parser, "", "plain"), "5");
        assert_eq!(parser.get_category("b").unwrap().rows, [["1", "2"]]);
        assert!(
            !parser
                .get_category("a")
                .unwrap()
                .headers
                .contains(&"novalue".to_string())
        );
    }
}
