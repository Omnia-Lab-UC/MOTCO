# Spec Delta

## ADDED Requirements

### Requirement: Study configurations accept null feature copies

The declarative study configuration SHALL accept `generator.null_feature_copies` in its baseline generator block and as an axis, wherever a generator setting is accepted. `null` and 0 SHALL mean absent. Null and negative-control cells SHALL keep the count of the parameters they are derived from. A configuration that does not use the key SHALL load, enumerate, hash and dump exactly as before.

#### Scenario: A configuration sets the count
- **WHEN** a configuration sets `generator.null_feature_copies` to 3
- **THEN** it loads and enumerates, every cell carries the count, its anchor and negative-control cells included, and their cell identifiers and signatures differ from the same configuration without the key

#### Scenario: Null equals omitted
- **WHEN** a configuration sets `generator.null_feature_copies` to `null` or to 0
- **THEN** it enumerates identically to one that omits the key, and its dumped form omits the key

#### Scenario: The count as an axis
- **WHEN** a design grid crosses `generator.null_feature_copies` over `null`, 3 and 15
- **THEN** enumeration emits one design point per value, and points that differ only in the count have different generator parameters

#### Scenario: An invalid count is rejected at load
- **WHEN** a configuration sets `generator.null_feature_copies` to a negative number or to a non-integer
- **THEN** loading fails with an error naming the key

#### Scenario: Committed configurations are unchanged
- **WHEN** every committed study configuration is enumerated after this change
- **THEN** its cell identifiers, signatures and matched seeds equal the pinned ones
