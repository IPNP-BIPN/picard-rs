//! `JAVASCRIPT_FILE`: htsjdk's `AbstractJavascriptFilter`, which Picard runs on Nashorn.
//!
//! Ported from `htsjdk.samtools.filter.AbstractJavascriptFilter`,
//! `htsjdk.samtools.filter.JavascriptSamRecordFilter` and
//! `htsjdk.variant.variantcontext.filter.JavascriptVariantFilter` at the versions Picard 3.4.0
//! ships. The script is compiled once and evaluated once per record, in one global scope that
//! holds `header` and the record (`record` for a read, `variant` for a variant), so what a script
//! declares survives from one record to the next, as it does with Nashorn's bindings.
//!
//! The record is given to the script as an object whose methods are the Java getters a filter
//! script calls (`record.getMappingQuality()`, `variant.getStart()`), each answering what the Java
//! one answers for that record. The script's last value decides, as `accept` reads it: a boolean is
//! itself, a number is accepted when its `intValue()` is one, and anything else is a rejection.

use boa_engine::object::builtins::JsArray;
use boa_engine::object::{FunctionObjectBuilder, ObjectInitializer};
use boa_engine::property::Attribute;
use boa_engine::{
    js_string, Context, JsNativeError, JsObject, JsValue, NativeFunction, Script, Source,
};

use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::TagValue;
use htsjdk_vcf::variant::{Value, VariantContext};

/// htsjdk's `Cigar`, its elements and their operators as a script sees them, made of the CIGAR's
/// text when the script asks for it.
///
/// shortcut: the methods that say what the CIGAR is, not all of `Cigar`'s; a script that calls
/// another one fails as on a method that does not exist. Add it here when a script needs it.
const CIGAR: &str = r#"(text) => {
    const elements = (text.match(/\d+\D/g) || []).map((element) => {
        const symbol = element.slice(-1), length = parseInt(element);
        const operator = { name: () => symbol == "=" ? "EQ" : symbol, toString: () => symbol };
        return {
            getLength: () => length, length,
            getOperator: () => operator, operator,
            toString: () => element,
        };
    });
    return {
        numCigarElements: () => elements.length,
        isEmpty: () => elements.length == 0, empty: elements.length == 0,
        getCigarElement: (i) => {
            if (!(i in elements)) throw new RangeError("java.lang.IndexOutOfBoundsException");
            return elements[i];
        },
        toString: () => text,
    };
}"#;

/// A compiled filter script and the engine it runs in.
pub struct JavascriptFilter {
    context: Context,
    script: Script,
    /// [`CIGAR`], compiled.
    cigar: JsObject,
}

/// A getter's answer, before it becomes a JavaScript value.
#[derive(Clone)]
enum Answer {
    Null,
    Bool(bool),
    Int(i64),
    Double(f64),
    Str(String),
    /// A `B` tag, which Java answers with a primitive array.
    Array(Vec<f64>),
    /// A CIGAR's text, which the script gets as an object.
    Cigar(String),
    /// `requireReadPaired` (SAMRecord.java:914): the getter throws.
    Unpaired,
}

/// A getter that takes a key: its name, the answers by key, and the answer for a key the record
/// lacks.
type Keyed = (&'static str, Vec<(String, Answer)>, Answer);

impl Answer {
    fn value(&self, context: &mut Context) -> JsValue {
        match self {
            Answer::Array(values) => {
                JsArray::from_iter(values.iter().map(|v| JsValue::from(*v)), context).into()
            }
            Answer::Null => JsValue::null(),
            Answer::Bool(b) => JsValue::from(*b),
            Answer::Int(i) => JsValue::from(*i as f64),
            Answer::Double(d) => JsValue::from(*d),
            Answer::Str(s) | Answer::Cigar(s) => JsValue::from(js_string!(s.as_str())),
            Answer::Unpaired => JsValue::undefined(),
        }
    }
}

/// The property Nashorn gives beside a getter: `getStart()` is also `start`, `isSNP()` also `SNP`
/// (`AbstractJavaLinker.decapitalize`).
fn property(getter: &str) -> String {
    let name = getter
        .strip_prefix("get")
        .or(getter.strip_prefix("is"))
        .unwrap_or(getter);
    let (first, rest) = name.split_at(1);
    if rest.starts_with(char::is_uppercase) {
        name.to_string()
    } else {
        first.to_lowercase() + rest
    }
}

impl JavascriptFilter {
    /// `new AbstractJavascriptFilter(scriptFile, header)`: the script is parsed here, and a syntax
    /// error is the reference's `RuntimeScriptException("Script error in input", ...)`.
    pub fn new(script: &str) -> Result<JavascriptFilter, String> {
        let mut context = Context::default();
        let script =
            Script::parse(Source::from_bytes(script), None, &mut context).map_err(|_| {
                "htsjdk.samtools.util.RuntimeScriptException: Script error in input".to_string()
            })?;
        // `bindings.put(DEFAULT_HEADER_KEY, header)`: the header is there, as an object.
        let header = ObjectInitializer::new(&mut context).build();
        context
            .register_global_property(js_string!("header"), header, Attribute::all())
            .map_err(|e| e.to_string())?;
        let cigar = context
            .eval(Source::from_bytes(CIGAR))
            .map_err(|e| e.to_string())?
            .as_object()
            .ok_or("CIGAR is not a function")?;
        Ok(JavascriptFilter {
            context,
            script,
            cigar,
        })
    }

    /// `accept(record)` with the record bound under `key` as an object of `getters`.
    fn accept(
        &mut self,
        key: &str,
        getters: Vec<(&'static str, Answer)>,
        maps: Vec<Keyed>,
    ) -> Result<bool, String> {
        let object = {
            let mut init = ObjectInitializer::new(&mut self.context);
            for (name, answer) in getters {
                let value = answer.value(init.context());
                let native = match answer {
                    Answer::Unpaired => NativeFunction::from_copy_closure(|_, _, _| {
                        Err(JsNativeError::error()
                            .with_message("Inappropriate call if not paired read")
                            .into())
                    }),
                    Answer::Cigar(_) => NativeFunction::from_copy_closure_with_captures(
                        |_, _, (cigar, text): &(JsObject, JsValue), context| {
                            cigar.call(&JsValue::undefined(), std::slice::from_ref(text), context)
                        },
                        (self.cigar.clone(), value),
                    ),
                    _ => NativeFunction::from_copy_closure_with_captures(
                        |_, _, value, _| Ok(value.clone()),
                        value,
                    ),
                };
                let getter = FunctionObjectBuilder::new(init.context().realm(), native)
                    .name(js_string!(name))
                    .build();
                init.property(js_string!(name), getter.clone(), Attribute::all());
                let name = js_string!(property(name));
                init.accessor(name, Some(getter), None, Attribute::all());
            }
            init.build()
        };
        // A getter that takes a key: the answers by key, and the Java default for a key the
        // record lacks (`null` from `getAttribute`, `false` from `hasAttribute`).
        for (name, entries, missing) in maps {
            let table = ObjectInitializer::new(&mut self.context).build();
            for (k, answer) in entries {
                let value = answer.value(&mut self.context);
                table
                    .set(js_string!(k.as_str()), value, false, &mut self.context)
                    .map_err(|e| e.to_string())?;
            }
            let missing = missing.value(&mut self.context);
            let getter = NativeFunction::from_copy_closure_with_captures(
                |_, args, (table, missing): &(JsObject, JsValue), context| {
                    let key = args
                        .first()
                        .cloned()
                        .unwrap_or_default()
                        .to_string(context)?;
                    if table.has_own_property(key.clone(), context)? {
                        table.get(key, context)
                    } else {
                        Ok(missing.clone())
                    }
                },
                (table, missing),
            );
            let function = FunctionObjectBuilder::new(self.context.realm(), getter)
                .name(js_string!(name))
                .length(1)
                .build();
            object
                .set(js_string!(name), function, false, &mut self.context)
                .map_err(|e| e.to_string())?;
        }
        self.context
            .global_object()
            .set(js_string!(key), object, false, &mut self.context)
            .map_err(|e| e.to_string())?;
        let result = self.script.evaluate(&mut self.context).map_err(|e| {
            format!("java.lang.RuntimeException: javax.script.ScriptException: {e}")
        })?;
        // `Boolean.TRUE.equals(result)`, or `((Number) result).intValue() == 1`.
        Ok(if let Some(b) = result.as_boolean() {
            b
        } else if let Some(d) = result.as_number() {
            d.is_finite() && d.trunc() == 1.0
        } else {
            false
        })
    }

    /// `JavascriptSamRecordFilter.filterOut(record) == !accept(record)`, with the read as `record`.
    pub fn accept_read(&mut self, record: &BamRecord, header: &SamHeader) -> Result<bool, String> {
        let flag = |bit: u16| Answer::Bool(record.flags & bit != 0);
        let of_pair = |bit: u16| match record.flags & 0x1 {
            0 => Answer::Unpaired,
            _ => flag(bit),
        };
        let contig = |index: i32| match header.sequences.get(index.max(0) as usize) {
            Some(sequence) if index >= 0 => Answer::Str(sequence.name.clone()),
            _ => Answer::Str("*".to_string()),
        };
        let unmapped = record.flags & 0x4 != 0;
        let reference_length: i64 = record
            .cigar
            .elements
            .iter()
            .filter(|e| e.op.consumes_reference_bases())
            .map(|e| e.length as i64)
            .sum();
        let tags: Vec<(String, Answer)> = record
            .tags
            .iter()
            .map(|(tag, value)| {
                let answer = match value {
                    TagValue::Str(s) => Answer::Str(s.clone()),
                    TagValue::Int(i) => Answer::Int(*i),
                    TagValue::Float(f) => Answer::Double(*f as f64),
                    TagValue::Char(c) => Answer::Str((*c as char).to_string()),
                    // The array as Java holds it: an unsigned one keeps its signed bits.
                    TagValue::ByteArray { values, .. } => {
                        Answer::Array(values.iter().map(|&v| v as f64).collect())
                    }
                    TagValue::ShortArray { values, .. } => {
                        Answer::Array(values.iter().map(|&v| v as f64).collect())
                    }
                    TagValue::IntArray { values, .. } => {
                        Answer::Array(values.iter().map(|&v| v as f64).collect())
                    }
                    TagValue::FloatArray(values) => {
                        Answer::Array(values.iter().map(|&v| v as f64).collect())
                    }
                };
                (tag.to_string(), answer)
            })
            .collect();
        let has: Vec<(String, Answer)> = tags
            .iter()
            .map(|(tag, _)| (tag.clone(), Answer::Bool(true)))
            .collect();
        let start = Answer::Int(record.alignment_start as i64);
        let end = Answer::Int(if unmapped {
            0
        } else {
            record.alignment_start as i64 + reference_length - 1
        });
        let bases = String::from_utf8_lossy(&record.read_bases).into_owned();
        let getters = vec![
            ("getReadName", Answer::Str(record.read_name.clone())),
            ("getReadLength", Answer::Int(record.read_bases.len() as i64)),
            (
                "getReadString",
                Answer::Str(if bases.is_empty() {
                    "*".to_string()
                } else {
                    bases
                }),
            ),
            ("getFlags", Answer::Int(record.flags as i64)),
            (
                "getMappingQuality",
                Answer::Int(record.mapping_quality as i64),
            ),
            ("getAlignmentStart", start.clone()),
            ("getStart", start),
            ("getAlignmentEnd", end.clone()),
            ("getEnd", end),
            ("getReferenceName", contig(record.reference_index)),
            (
                "getContig",
                if unmapped {
                    Answer::Null
                } else {
                    contig(record.reference_index)
                },
            ),
            (
                "getReferenceIndex",
                Answer::Int(record.reference_index as i64),
            ),
            ("getMateReferenceName", contig(record.mate_reference_index)),
            (
                "getMateAlignmentStart",
                Answer::Int(record.mate_alignment_start as i64),
            ),
            (
                "getInferredInsertSize",
                Answer::Int(record.inferred_insert_size as i64),
            ),
            ("getCigarString", Answer::Str(record.cigar.to_text())),
            ("getCigar", Answer::Cigar(record.cigar.to_text())),
            ("getReadPairedFlag", flag(0x1)),
            ("getProperPairFlag", of_pair(0x2)),
            ("getReadUnmappedFlag", flag(0x4)),
            ("getMateUnmappedFlag", of_pair(0x8)),
            ("getReadNegativeStrandFlag", flag(0x10)),
            ("getMateNegativeStrandFlag", of_pair(0x20)),
            ("getFirstOfPairFlag", of_pair(0x40)),
            ("getSecondOfPairFlag", of_pair(0x80)),
            ("getNotPrimaryAlignmentFlag", flag(0x100)),
            ("isSecondaryAlignment", flag(0x100)),
            ("getReadFailsVendorQualityCheckFlag", flag(0x200)),
            ("getDuplicateReadFlag", flag(0x400)),
            ("getSupplementaryAlignmentFlag", flag(0x800)),
            ("isSecondaryOrSupplementary", flag(0x100 | 0x800)),
        ];
        self.accept(
            "record",
            getters,
            vec![
                ("getAttribute", tags, Answer::Null),
                ("hasAttribute", has, Answer::Bool(false)),
            ],
        )
    }

    /// `JavascriptVariantFilter.accept(variant)`, with the variant as `variant`.
    pub fn accept_variant(&mut self, variant: &VariantContext) -> Result<bool, String> {
        let attribute = |value: &Value| -> Answer {
            match value {
                Value::Int(i) => Answer::Int(*i),
                Value::Double(d) => Answer::Double(*d),
                Value::Bool(b) => Answer::Bool(*b),
                Value::Str(s) => Answer::Str(s.clone()),
                Value::Missing => Answer::Null,
                Value::List(_) => value.format().map_or(Answer::Null, Answer::Str),
            }
        };
        let attributes: Vec<(String, Answer)> = variant
            .attributes
            .iter()
            .map(|(k, v)| (k.clone(), attribute(v)))
            .collect();
        let has: Vec<(String, Answer)> = variant
            .attributes
            .iter()
            .map(|(k, _)| (k.clone(), Answer::Bool(true)))
            .collect();
        let snp =
            variant.alleles.iter().all(|a| a.base_string().len() == 1) && variant.alleles.len() > 1;
        let indel = variant.alleles.len() > 1
            && variant.alleles.iter().skip(1).all(|a| {
                let b = a.base_string();
                !b.is_empty() && b.chars().all(|c| "ACGTNacgtn".contains(c))
            })
            && variant
                .alleles
                .iter()
                .any(|a| a.base_string().len() != variant.alleles[0].base_string().len());
        let getters = vec![
            ("getContig", Answer::Str(variant.contig.clone())),
            ("getChr", Answer::Str(variant.contig.clone())),
            ("getStart", Answer::Int(variant.start)),
            ("getEnd", Answer::Int(variant.stop)),
            ("getID", Answer::Str(variant.id.clone())),
            (
                "getPhredScaledQual",
                Answer::Double(variant.phred_scaled_qual()),
            ),
            ("isFiltered", Answer::Bool(variant.is_filtered())),
            ("isVariant", Answer::Bool(variant.is_variant())),
            ("isSNP", Answer::Bool(snp)),
            ("isIndel", Answer::Bool(indel)),
            ("getNAlleles", Answer::Int(variant.alleles.len() as i64)),
            ("getNSamples", Answer::Int(variant.genotypes.len() as i64)),
        ];
        self.accept(
            "variant",
            getters,
            vec![
                ("getAttribute", attributes, Answer::Null),
                ("hasAttribute", has, Answer::Bool(false)),
            ],
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use htsjdk_bam::cigar::{Cigar, CigarElement, Op};

    /// Whether `script` accepts a mapped read at 101 with the CIGAR `3S10M`, paired or not.
    fn accepts(script: &str, flags: u16) -> Result<bool, String> {
        let element = |length, op| CigarElement { length, op };
        let read = BamRecord {
            read_name: "r".into(),
            flags,
            reference_index: 0,
            alignment_start: 101,
            mapping_quality: 60,
            cigar: Cigar::new(vec![element(3, Op::S), element(10, Op::M)]),
            mate_reference_index: -1,
            mate_alignment_start: 0,
            inferred_insert_size: 0,
            read_bases: vec![b'A'; 13],
            base_qualities: vec![30; 13],
            tags: Default::default(),
        };
        let filter = JavascriptFilter::new(script);
        filter?.accept_read(&read, &SamHeader::default())
    }

    /// What the two scripts of `FilterSamReadsTest.dataTestJsFilter` (:191) ask of a read, and that
    /// `getLength()`, the only name `CigarElement` has for it, is a number under `length`.
    #[test]
    fn a_script_reads_the_start_and_the_cigar_as_htsjdk_gives_them() {
        assert_eq!(accepts("record.getStart() % 2 == 1", 0), Ok(true));
        assert_eq!(
            accepts("record.start == 101 && record.end == 110", 0),
            Ok(true)
        );
        let first = "var ce = record.getCigar().getCigarElement(0); ce.getOperator().name() == 'S'";
        assert_eq!(accepts(&format!("{first} && ce.length > 2"), 0), Ok(true));
        assert!(accepts(&format!("{first} && ce.length() > 2"), 0).is_err());
        assert!(accepts("record.getCigar().getCigarElement(2)", 0).is_err());
    }

    /// `SAMRecord.requireReadPaired` (:914): an unpaired read has no answer about its pair, and the
    /// run stops there.
    #[test]
    fn a_question_about_the_pair_of_an_unpaired_read_throws() {
        assert!(accepts("record.getFirstOfPairFlag()", 0).is_err());
        assert!(accepts("record.firstOfPairFlag", 0).is_err());
        assert_eq!(accepts("record.firstOfPairFlag", 0x41), Ok(true));
    }
}
