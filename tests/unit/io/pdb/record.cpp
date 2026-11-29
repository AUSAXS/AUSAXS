#include <catch2/catch_test_macros.hpp>

#include <io/pdb/Record.h>

using namespace ausaxs;
using namespace io::pdb;

TEST_CASE("Record::get_type") {
    CHECK(Record::get_type("ATOM") == RecordType::ATOM);
    CHECK(Record::get_type("HETATM") == RecordType::ATOM);
    CHECK(Record::get_type("TER") == RecordType::TERMINATE);
    CHECK(Record::get_type("HEADER") == RecordType::HEADER);
    CHECK(Record::get_type("CONECT") == RecordType::FOOTER);
}

TEST_CASE("Record::find_type") {
    CHECK(Record::find_type("ATOM  ") == RecordType::ATOM);
    CHECK(Record::find_type("ANISOU") == RecordType::NOTYPE);
    CHECK_FALSE(Record::find_type("FOOBAR").has_value());
    CHECK_THROWS(Record::get_type("FOOBAR"));
}

TEST_CASE("Record::parse_integer") {
    CHECK(Record::parse_integer("99999", 5) == 99999);
    CHECK(Record::parse_integer("-12", 4) == -12);

    // hybrid-36 continues where the decimal column ends, first in upper then in lower case
    CHECK(Record::parse_integer("A0000", 5) == 100000);
    CHECK(Record::parse_integer("A0001", 5) == 100001);
    CHECK(Record::parse_integer("ZZZZZ", 5).value()+1 == Record::parse_integer("a0000", 5));
    CHECK(Record::parse_integer("A000", 4) == 10000);
    CHECK(Record::parse_integer("ZZZZ", 4).value()+1 == Record::parse_integer("a000", 4));

    CHECK_FALSE(Record::parse_integer("*****", 5).has_value());
    CHECK_FALSE(Record::parse_integer("186a0", 5).has_value());
    CHECK_FALSE(Record::parse_integer("A000", 5).has_value());
    CHECK_FALSE(Record::parse_integer("Aa000", 5).has_value());
}
