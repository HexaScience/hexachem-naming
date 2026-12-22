//! Enums whose variants are the values of a column in the tables.

/// An enum whose variants are the values of a column in the tables.
pub(crate) trait TableValue: Sized {
    /// The variant that the tables write as `text`.
    fn from_table(text: &str) -> Option<Self>;

    /// The text of the tables, for a message.
    fn as_table(&self) -> &'static str;
}

/// Declares an enum together with the texts that the tables of OPSIN use for its variants.
///
/// The vocabulary calls `from_table` while it loads. A text without a variant gives `None`, which
/// is a wrong table. After loading, only the variants are compared.
macro_rules! table_enum {
    ($(#[$about:meta])* $name:ident {
        $($(#[$note:meta])* $variant:ident = $text:literal,)+
    }) => {
        $(#[$about])*
        #[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
        pub(crate) enum $name {
            $($(#[$note])* $variant,)+
        }

        impl $crate::tree::table_enum::TableValue for $name {
            fn from_table(text: &str) -> Option<Self> {
                match text {
                    $($text => Some(Self::$variant),)+
                    _ => None,
                }
            }

            fn as_table(&self) -> &'static str {
                match self {
                    $(Self::$variant => $text,)+
                }
            }
        }
    };
}

pub(super) use table_enum;
