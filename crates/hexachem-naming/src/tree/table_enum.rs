//! Enums whose variants are the values of a column in the tables.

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

        impl $name {
            /// The variant that the tables write as `text`.
            pub(crate) fn from_table(text: &str) -> Option<Self> {
                match text {
                    $($text => Some(Self::$variant),)+
                    _ => None,
                }
            }

            /// The text of the tables, for a message.
            pub(crate) const fn as_table(self) -> &'static str {
                match self {
                    $(Self::$variant => $text,)+
                }
            }
        }
    };
}

pub(super) use table_enum;
