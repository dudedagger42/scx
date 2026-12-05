// Written for solidcorex. Apache-2.0.
//! Why a document cannot be written. Every cause has a kind and a stable name.

use core::fmt;

use scx_brep::Entity;
use scx_mass::MassError;
use scx_num::error::{ErrorKind, chain};
use scx_p21::P21Error;

/// A curve or surface kind that has no form in the file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Unwritable {
    /// A curve kind the writer has no ISO 10303-42 form for.
    Curve,
    /// A surface kind the writer has no ISO 10303-42 form for: a procedural surface (a
    /// revolution or an extrusion) is written only when its exact net is asked for, which is
    /// not built yet.
    Surface,
}

/// What is wrong with one body.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum BodyCause {
    /// A face's surface or an edge's curve has no form in the file.
    Unwritable {
        /// The face or edge.
        at: Entity,
        /// What is missing.
        what: Unwritable,
    },
    /// A shell holds wire edges or lone vertices; STEP's solids and surface models have none.
    WireOrVertex {
        /// The shell.
        at: Entity,
    },
    /// A solid region has no shell that bounds it from outside, or has two.
    NoOuterShell {
        /// The region.
        at: Entity,
    },
    /// A number that is not finite (a coordinate, a weight, a knot) has no form in a file.
    NotFinite,
    /// The shells of a solid region could not be told apart (the certified volume sign).
    Sign(MassError),
}

/// Why a document is not written.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum WriteError {
    /// No part, a root that is not one, or no body with a face in the parts the root reaches.
    Nothing,
    /// A child that is not one of the parts.
    BadReference {
        /// The part with the bad child.
        part: usize,
    },
    /// A part that contains itself, or a tree deeper than [`MAX_LEVELS`](crate::write::MAX_LEVELS).
    Recursive,
    /// A body that does not write.
    Body {
        /// The part.
        part: usize,
        /// The body in it.
        body: usize,
        /// Why.
        cause: BodyCause,
    },
    /// The exchange structure refused an instance.
    Exchange(Box<P21Error>),
}

impl BodyCause {
    /// The class of the cause (01 §5).
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Unwritable { .. } | Self::WireOrVertex { .. } => ErrorKind::Unsupported,
            Self::NoOuterShell { .. } | Self::NotFinite => ErrorKind::Refused,
            Self::Sign(e) => e.kind(),
        }
    }

    /// The stable name of the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Unwritable { .. } => "step_write_unwritable",
            Self::WireOrVertex { .. } => "step_write_wire_or_vertex",
            Self::NoOuterShell { .. } => "step_write_no_outer_shell",
            Self::NotFinite => "step_write_not_finite",
            Self::Sign(_) => "step_write_sign",
        }
    }
}

impl WriteError {
    /// The class of the error (01 §5).
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Nothing | Self::BadReference { .. } | Self::Recursive => ErrorKind::Refused,
            Self::Body { cause, .. } => cause.kind(),
            Self::Exchange(e) => e.kind(),
        }
    }

    /// The stable name of the cause, unique in the crate.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Nothing => "step_write_nothing",
            Self::BadReference { .. } => "step_write_bad_reference",
            Self::Recursive => "step_write_recursive",
            Self::Body { cause, .. } => cause.name(),
            Self::Exchange(e) => e.name(),
        }
    }

    /// The error with its causes on one line.
    pub fn one_line(&self) -> impl fmt::Display + '_ {
        chain(self)
    }
}

/// The entity's kind as words, with its article.
const fn word(at: Entity) -> &'static str {
    match at {
        Entity::Region(_) => "the region",
        Entity::Shell(_) => "the shell",
        Entity::Face(_) => "the face",
        Entity::Edge(_) => "the edge",
        Entity::Vertex(_) => "the vertex",
    }
}

impl fmt::Display for BodyCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unwritable { at, what } => {
                let kind = match what {
                    Unwritable::Curve => "curve",
                    Unwritable::Surface => "surface",
                };
                write!(
                    f,
                    "{} has a {kind} of a kind the file has no form for",
                    word(*at)
                )
            }
            Self::WireOrVertex { at } => {
                write!(f, "{} holds wire edges or lone vertices", word(*at))
            }
            Self::NoOuterShell { at } => {
                write!(
                    f,
                    "{} has no single shell bounding it from outside",
                    word(*at)
                )
            }
            Self::NotFinite => f.write_str("a number is not finite"),
            Self::Sign(_) => f.write_str("the volume sign of a shell is not decided"),
        }
    }
}

impl fmt::Display for WriteError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Nothing => f.write_str("nothing to write"),
            Self::BadReference { part } => write!(f, "part {part} has a child that is not a part"),
            Self::Recursive => f.write_str("the part tree contains a part inside itself"),
            Self::Body { part, body, cause } => {
                write!(f, "body {body} of part {part}: {cause}")
            }
            Self::Exchange(_) => f.write_str("the exchange structure refused an instance"),
        }
    }
}

impl std::error::Error for BodyCause {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Sign(e) => Some(e),
            _ => None,
        }
    }
}

impl std::error::Error for WriteError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Exchange(e) => Some(e.as_ref()),
            Self::Body { cause, .. } => Some(cause),
            _ => None,
        }
    }
}

impl From<P21Error> for WriteError {
    fn from(e: P21Error) -> Self {
        Self::Exchange(Box::new(e))
    }
}
