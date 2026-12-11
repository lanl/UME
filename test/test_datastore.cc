/*
  Copyright (c) 2023, Triad National Security, LLC. All rights reserved.

  This is open source software; you can redistribute it and/or modify it under
  the terms of the BSD-3 License. If software is modified to produce derivative
  works, such modified software should be clearly marked, so as not to confuse
  it with the version available from LANL. Full text of the BSD-3 License can be
  found in the LICENSE.md file, and the full assertion of copyright in the
  NOTICE.md file.
*/

#include "Ume/Datastore.hh"
#include "Ume/index_map.hh"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <iostream>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

using dsptr = Ume::Datastore::dsptr;
using wptr = Ume::Datastore *;
using wlist = std::vector<wptr>;

void flatten(wptr curr, wlist &nodes) {
  nodes.push_back(curr);
  for (auto &c : curr->children_) {
    flatten(c.get(), nodes);
  }
}

TEST_CASE("DS ROOT", "[Datastore]") {
  dsptr root = Ume::Datastore::create_root();
  CHECK(root->name() == "root");
  CHECK(root->path() == "/root");
  wlist nodes;
  flatten(root.get(), nodes);
  REQUIRE(nodes.size() == 1);
}

TEST_CASE("DS ROOT+1", "[Datastore]") {
  dsptr root = Ume::Datastore::create_root();
  {
    wptr child1 = Ume::Datastore::create_child(root.get(), "child1");
    CHECK(child1->name() == "child1");
    CHECK(child1->path() == "/root/child1");
  }
  wlist nodes;
  flatten(root.get(), nodes);
  REQUIRE(nodes.size() == 2);
}

TEST_CASE("DS ROOT+2", "[Datastore]") {
  dsptr root = Ume::Datastore::create_root();
  {
    wptr child1 = Ume::Datastore::create_child(root.get(), "child1");
    CHECK(child1->name() == "child1");
    CHECK(child1->path() == "/root/child1");
    wptr child2 = Ume::Datastore::create_child(root.get(), "child2");
    CHECK(child2->name() == "child2");
    CHECK(child2->path() == "/root/child2");
  }
  wlist nodes;
  flatten(root.get(), nodes);

  REQUIRE(nodes.size() == 3);
}

TEST_CASE("DS ROOT+1+1", "[Datastore]") {
  dsptr root = Ume::Datastore::create_root();
  {
    wptr child1 = Ume::Datastore::create_child(root.get(), "child1");
    CHECK(child1->name() == "child1");
    CHECK(child1->path() == "/root/child1");
    wptr child2 = Ume::Datastore::create_child(child1, "child2");
    CHECK(child2->name() == "child2");
    CHECK(child2->path() == "/root/child1/child2");
  }
  wlist nodes;
  flatten(root.get(), nodes);

  REQUIRE(nodes.size() == 3);
}

TEST_CASE("DS scalar insert", "[Datastore]") {
  dsptr root = Ume::Datastore::create_root();
  std::unique_ptr<Ume::DS_Entry> foo = std::make_unique<Ume::DS_Entry>();
  foo->set_type(Ume::Datastore::Types::DBL);
  root->insert("some_dbl", std::move(foo));
  {
    auto &v = root->access_dbl("some_dbl");
    v = 4;
  }
  auto const &v = root->caccess_dbl("some_dbl");
  REQUIRE(v == 4);
}

class Boring : public Ume::DS_Entry {
public:
  Boring() : Ume::DS_Entry(Types::INTV) {
    auto &a = std::get<INTV_T>(data_);
    a.resize(50);
  };
  ~Boring() = default;
};

TEST_CASE("DS boring insert", "[Datastore]") {
  dsptr root = Ume::Datastore::create_root();
  root->insert("boring", std::make_unique<Boring>());
  auto const &d = root->caccess_intv("boring");
  REQUIRE(d.size() == 50);
}

/* insert refuses a key that is already present, says so, and leaves the entry
   that holds the key in place: the first insert wins. */
TEST_CASE("DS insert refuses a duplicate key", "[Datastore]") {
  using Types = Ume::Datastore::Types;
  dsptr root = Ume::Datastore::create_root();
  REQUIRE(root->insert("key", std::make_unique<Ume::DS_Entry>(Types::INT)));
  root->access_int("key") = 1;
  int const *const first = &root->caccess_int("key");

  CHECK_FALSE(root->insert("key", std::make_unique<Ume::DS_Entry>(Types::INT)));
  CHECK(&root->caccess_int("key") == first);
  CHECK(root->caccess_int("key") == 1);

  /* Positive control: a new key is accepted, and is an entry of its own. */
  CHECK(root->insert("other", std::make_unique<Ume::DS_Entry>(Types::INT)));
  CHECK(&root->caccess_int("other") != first);
  CHECK(root->caccess_int("other") == 0);
}

/* A name that a datastore does not hold is looked up in its parent, and so on
   up to the root, through both the mutable and the const accessors.  The
   nearest datastore that holds the name wins. */
TEST_CASE("DS lookup falls back to the parent chain", "[Datastore]") {
  using Types = Ume::Datastore::Types;
  dsptr root = Ume::Datastore::create_root();
  wptr child = Ume::Datastore::create_child(root.get(), "child");
  wptr grandchild = Ume::Datastore::create_child(child, "grandchild");
  REQUIRE(root->insert("shared", std::make_unique<Ume::DS_Entry>(Types::INT)));
  root->access_int("shared") = 7;
  int const *const in_root = &root->caccess_int("shared");

  CHECK(&child->access_int("shared") == in_root);
  CHECK(&child->caccess_int("shared") == in_root);
  CHECK(&grandchild->access_int("shared") == in_root);
  CHECK(&grandchild->caccess_int("shared") == in_root);
  CHECK(grandchild->caccess_int("shared") == 7);

  /* Positive control: the same name in the child shadows the root's for the
     child and the grandchild, and not for the root. */
  REQUIRE(child->insert("shared", std::make_unique<Ume::DS_Entry>(Types::INT)));
  int const *const in_child = &child->caccess_int("shared");
  CHECK(in_child != in_root);
  CHECK(&grandchild->access_int("shared") == in_child);
  CHECK(&grandchild->caccess_int("shared") == in_child);
  CHECK(&root->caccess_int("shared") == in_root);
}

namespace {

using Catch::Matchers::ContainsSubstring;
using Types = Ume::Datastore::Types;

std::vector<int> contents(std::span<int const> const s) {
  return {s.begin(), s.end()};
}

//! A root datastore holding an empty int map "v" as INTV_T and "a" as INTA_T
dsptr two_int_maps() {
  dsptr root = Ume::Datastore::create_root();
  REQUIRE(root->insert("v", std::make_unique<Ume::DS_Entry>(Types::INTV)));
  REQUIRE(root->insert("a", std::make_unique<Ume::DS_Entry>(Types::INTA)));
  return root;
}

} // namespace

/* The same calls read and replace an int map whether the Datastore stores it
   as a std::vector or as a DualView, and the map takes the assigned length. */
TEST_CASE("index map: read and assign both storage types", "[Datastore]") {
  dsptr root = two_int_maps();
  std::vector<int> const first{3, 1, 4, 1, 5, 9};
  std::vector<int> const second{2, 7};

  for (char const *const name : {"v", "a"}) {
    CAPTURE(name);
    Ume::assign_index_map(*root, name, first);
    CHECK(contents(Ume::host_index_map(*root, name)) == first);

    /* Positive control: a second assignment of other values, and another
       length, is what the next read sees. */
    Ume::assign_index_map(*root, name, second);
    CHECK(contents(Ume::host_index_map(*root, name)) == second);
    CHECK(contents(Ume::host_index_map(*root, name)) != first);
  }

  /* The stored fields themselves hold what was assigned. */
  CHECK(root->caccess_intv("v") == second);
  auto const h = Ume::host_read(root->caccess_inta("a"));
  CHECK(std::vector<int>(h.data(), h.data() + h.extent(0)) == second);

  /* For a vector the span is the stored vector, not a copy. */
  CHECK(
      Ume::host_index_map(*root, "v").data() == root->caccess_intv("v").data());

  /* A child datastore finds both maps in its parent, as the accessors do. */
  Ume::Datastore *const child =
      Ume::Datastore::create_child(root.get(), "child");
  CHECK(contents(Ume::host_index_map(*child, "v")) == second);
  CHECK(contents(Ume::host_index_map(*child, "a")) == second);
}

TEST_CASE("index map: an empty map, both storage types", "[Datastore]") {
  dsptr root = two_int_maps();
  for (char const *const name : {"v", "a"}) {
    CAPTURE(name);
    CHECK(Ume::host_index_map(*root, name).empty());

    /* Positive control: a non-empty assignment is seen, and an empty one
       empties the map again. */
    Ume::assign_index_map(*root, name, std::vector<int>{6});
    CHECK(contents(Ume::host_index_map(*root, name)) == std::vector<int>{6});
    Ume::assign_index_map(*root, name, std::span<int const>{});
    CHECK(Ume::host_index_map(*root, name).empty());
  }
  CHECK(root->caccess_intv("v").empty());
  CHECK(root->caccess_inta("a").extent(0) == 0);
}

/* A name that is absent, or that holds something other than an int map, is a
   std::logic_error naming the map, not std::bad_variant_access. */
TEST_CASE("index map: not an int map", "[Datastore]") {
  dsptr root = two_int_maps();
  REQUIRE(root->insert("d", std::make_unique<Ume::DS_Entry>(Types::DBLV)));
  REQUIRE(root->insert("i", std::make_unique<Ume::DS_Entry>(Types::INT)));
  std::vector<int> const values{1, 2};

  for (char const *const name : {"d", "i", "missing"}) {
    CAPTURE(name);
    auto const named = ContainsSubstring(std::string{'"'} + name + '"');
    CHECK_THROWS_AS(Ume::host_index_map(*root, name), std::logic_error);
    CHECK_THROWS_WITH(Ume::host_index_map(*root, name), named);
    CHECK_THROWS_AS(
        Ume::assign_index_map(*root, name, values), std::logic_error);
    CHECK_THROWS_WITH(Ume::assign_index_map(*root, name, values), named);
  }

  /* Positive control: the same calls on the two int maps do not throw. */
  for (char const *const name : {"v", "a"}) {
    CAPTURE(name);
    CHECK_NOTHROW(Ume::assign_index_map(*root, name, values));
    CHECK_NOTHROW((void)Ume::host_index_map(*root, name));
  }
}

/* Datastore::holds answers for an entry in a parent, and is false, not an
   abort, for a missing name or another type. */
TEST_CASE("DS holds", "[Datastore]") {
  dsptr root = two_int_maps();
  Ume::Datastore *const child =
      Ume::Datastore::create_child(root.get(), "child");
  CHECK(child->holds<Ume::DS_Types::INTV_T>("v"));
  CHECK(child->holds<Ume::DS_Types::INTA_T>("a"));
  CHECK_FALSE(child->holds<Ume::DS_Types::INTA_T>("v"));
  CHECK_FALSE(child->holds<Ume::DS_Types::INTV_T>("a"));
  CHECK_FALSE(child->holds<Ume::DS_Types::INTV_T>("missing"));
}
