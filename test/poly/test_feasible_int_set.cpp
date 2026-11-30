#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "../polyxx/doctest.h"

#include <poly.h>
#include <feasibility_set_int.h>

#include <polyxx.h>
using namespace poly;
using namespace std;

/**
 * Struct to handle a list of lp_integer_t (and proper deallocate it)
 */
struct integer_list {
private:
  vector<lp_integer_t> *v;
public:
  integer_list() : v(new vector<lp_integer_t>()) {}
  integer_list(initializer_list<int> values) : integer_list() {
    for (int x : values) {
      lp_integer_t tmp;
      lp_integer_construct_from_int(lp_Z, &tmp, x);
      this->v->push_back(tmp);
    }
  }
  integer_list(const integer_list &other) : integer_list() {
    for (const lp_integer_t x : *other.v) {
      lp_integer_t tmp;
      lp_integer_construct_copy(lp_Z, &tmp, &x);
      this->v->push_back(tmp);
    }
  }
  integer_list(integer_list &&other) noexcept : v(other.v) {
    other.v = nullptr;
  }
  ~integer_list() {
    if (this->v == nullptr) return;
    for (lp_integer_t i : *this->v) {
      lp_integer_destruct(&i);
    }
    delete this->v;
  }
  lp_feasibility_set_int_t* gen_set(lp_int_ring_t *K, bool inverted) const {
    return lp_feasibility_set_int_new_from_integer(K, this->v->data(), this->v->size(), inverted);
  }
  lp_feasibility_set_int_t* gen_set(IntegerRing &K, bool inverted) const {
    return this->gen_set(K.get_internal(), inverted);
  }
  const lp_integer_t* data() const { return this->v->data(); }
  size_t size() const { return this->v->size(); }
};


TEST_CASE("feasibility_set_int::construct") {
  lp_integer_t prime;
  lp_integer_construct_from_int(lp_Z, &prime, 13);
  lp_int_ring_t *K = lp_int_ring_create(&prime, 1);

  SUBCASE("feasibility_set_int::construct::full") {
    lp_feasibility_set_int_t *set = lp_feasibility_set_int_new_full(K);
    CHECK(!lp_feasibility_set_int_is_empty(set));
    CHECK(lp_feasibility_set_int_is_full(set));
    CHECK(!lp_feasibility_set_int_is_point(set));
    lp_feasibility_set_int_delete(set);
  }
  SUBCASE("feasibility_set_int::construct::empty") {
    lp_feasibility_set_int_t *set = lp_feasibility_set_int_new_empty(K);
    CHECK(lp_feasibility_set_int_is_empty(set));
    CHECK(!lp_feasibility_set_int_is_full(set));
    CHECK(!lp_feasibility_set_int_is_point(set));
    lp_feasibility_set_int_delete(set);
  }
  SUBCASE("feasibility_set_int::construct::integer") {
    integer_list l({2,1,4,3});
    lp_feasibility_set_int_t *set = lp_feasibility_set_int_new_from_integer(K, l.data(), l.size(), false);
    CHECK_FALSE(lp_feasibility_set_int_is_empty(set));
    CHECK_FALSE(lp_feasibility_set_int_is_full(set));
    CHECK(lp_feasibility_set_int_size_approx(set) == 4);
    lp_feasibility_set_int_delete(set);
  }
  SUBCASE("feasibility_set_int::construct::point") {
    integer_list l({2});
    lp_feasibility_set_int_t *set = lp_feasibility_set_int_new_from_integer(K, l.data(), l.size(), false);
    CHECK(!lp_feasibility_set_int_is_empty(set));
    CHECK(!lp_feasibility_set_int_is_full(set));
    CHECK(lp_feasibility_set_int_is_point(set));
    lp_feasibility_set_int_delete(set);
  }
  SUBCASE("feasibility_set_int::construct::point_inv") {
    integer_list l({0,1,/*2,*/3,4,5,6,7,8,9,10,11,12});
    lp_feasibility_set_int_t *set = lp_feasibility_set_int_new_from_integer(K, l.data(), l.size(), true);
    CHECK(!lp_feasibility_set_int_is_empty(set));
    CHECK(!lp_feasibility_set_int_is_full(set));
    CHECK(lp_feasibility_set_int_is_point(set));
    lp_feasibility_set_int_delete(set);
  }
  SUBCASE("feasibility_set_int::construct::integer::invert") {
    integer_list l({2,1,4,3});
    lp_feasibility_set_int_t *set = lp_feasibility_set_int_new_from_integer(K, l.data(), l.size(), true);
    CHECK_FALSE(lp_feasibility_set_int_is_empty(set));
    CHECK_FALSE(lp_feasibility_set_int_is_full(set));
    CHECK(lp_feasibility_set_int_size_approx(set) == 9);
    CHECK(!lp_feasibility_set_int_contains(set, Integer(3).get_internal()));
    CHECK(!lp_feasibility_set_int_contains(set, Integer(1).get_internal()));
    CHECK(lp_feasibility_set_int_contains(set, Integer(-1).get_internal()));
    CHECK(lp_feasibility_set_int_contains(set, Integer(13).get_internal()));
    CHECK(!lp_feasibility_set_int_contains(set, Integer(14).get_internal()));
    lp_feasibility_set_int_delete(set);
  }
  SUBCASE("feasibility_set_int::construct::integer::duplicates") {
    integer_list l({1,2,2,14});
    lp_feasibility_set_int_t *set = lp_feasibility_set_int_new_from_integer(K, l.data(), l.size(), false);
    CHECK_FALSE(lp_feasibility_set_int_is_empty(set));
    CHECK_FALSE(lp_feasibility_set_int_is_full(set));
    CHECK(lp_feasibility_set_int_size_approx(set) == 2);
    lp_feasibility_set_int_delete(set);
  }

  CHECK_EQ(K->ref_count, 1);
  lp_int_ring_detach(K);
  lp_integer_destruct(&prime);
}

TEST_CASE("feasibility_set_int::intersect::inv") {
  Integer prime(7);
  IntegerRing K(prime, true);

  lp_feasibility_set_int_t *set1 = integer_list({1,2,3}).gen_set(K, false);
  lp_feasibility_set_int_t *set2 = integer_list({2,3}).gen_set(K, false);
  lp_feasibility_set_int_t *set1_inv = integer_list({0,4,5,6}).gen_set(K, true);
  lp_feasibility_set_int_t *set2_inv = integer_list({0,1,4,5,6}).gen_set(K, true);

  SUBCASE("feasibility_set_int::intersect::inv1") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(set1, set2, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 2);
    CHECK(status == LP_FEASIBILITY_SET_INT_S2);
    CHECK(lp_feasibility_set_int_eq(s, set2));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::intersect::inv2") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(set1, set2_inv, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 2);
    CHECK(status == LP_FEASIBILITY_SET_INT_S2);
    CHECK(lp_feasibility_set_int_eq(s, set2));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::intersect::inv3") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(set1_inv, set2, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 2);
    CHECK(status == LP_FEASIBILITY_SET_INT_S2);
    CHECK(lp_feasibility_set_int_eq(s, set2));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::intersect::inv4") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(set1_inv, set2_inv, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 2);
    CHECK(status == LP_FEASIBILITY_SET_INT_S2);
    CHECK(lp_feasibility_set_int_eq(s, set2));
    lp_feasibility_set_int_delete(s);
  }

  lp_feasibility_set_int_delete(set1);
  lp_feasibility_set_int_delete(set1_inv);
  lp_feasibility_set_int_delete(set2);
  lp_feasibility_set_int_delete(set2_inv);

  CHECK_EQ(K.get_internal()->ref_count, 1);
}

TEST_CASE("feasibility_set_int::intersect::inv_dual") {
  Integer prime(7);
  IntegerRing K(prime, true);

  lp_feasibility_set_int_t *set2 = integer_list({1,2,3}).gen_set(K, false);
  lp_feasibility_set_int_t *set1 = integer_list({2,3}).gen_set(K, false);
  lp_feasibility_set_int_t *set2_inv = integer_list({0,4,5,6}).gen_set(K, true);
  lp_feasibility_set_int_t *set1_inv = integer_list({0,1,4,5,6}).gen_set(K, true);

  SUBCASE("feasibility_set_int::intersect::inv_dual1") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(set1, set2, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 2);
    CHECK(status == LP_FEASIBILITY_SET_INT_S1);
    CHECK(lp_feasibility_set_int_eq(s, set1));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::intersect::inv_dual2") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(set1, set2_inv, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 2);
    CHECK(status == LP_FEASIBILITY_SET_INT_S1);
    CHECK(lp_feasibility_set_int_eq(s, set1));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::intersect::inv_dual") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(set1_inv, set2, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 2);
    CHECK(status == LP_FEASIBILITY_SET_INT_S1);
    CHECK(lp_feasibility_set_int_eq(s, set1));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::intersect::inv4_dual") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(set1_inv, set2_inv, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 2);
    CHECK(status == LP_FEASIBILITY_SET_INT_S1);
    CHECK(lp_feasibility_set_int_eq(s, set1));
    lp_feasibility_set_int_delete(s);
  }

  lp_feasibility_set_int_delete(set1);
  lp_feasibility_set_int_delete(set1_inv);
  lp_feasibility_set_int_delete(set2);
  lp_feasibility_set_int_delete(set2_inv);

  CHECK_EQ(K.get_internal()->ref_count, 1);
}

TEST_CASE("feasibility_set_int::union::inv") {
  Integer prime(7);
  IntegerRing K(prime, true);

  lp_feasibility_set_int_t *set1 = integer_list({1,2,3}).gen_set(K, false);
  lp_feasibility_set_int_t *set2 = integer_list({2,3}).gen_set(K, false);
  lp_feasibility_set_int_t *set1_inv = integer_list({0,4,5,6}).gen_set(K, true);
  lp_feasibility_set_int_t *set2_inv = integer_list({0,1,4,5,6}).gen_set(K, true);

  SUBCASE("feasibility_set_int::union::inv1") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_union_with_status(set1, set2, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 3);
    CHECK(status == LP_FEASIBILITY_SET_INT_S1);
    CHECK(lp_feasibility_set_int_eq(s, set1));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::union::inv2") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_union_with_status(set1, set2_inv, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 3);
    CHECK(status == LP_FEASIBILITY_SET_INT_S1);
    CHECK(lp_feasibility_set_int_eq(s, set1));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::union::inv3") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_union_with_status(set1_inv, set2, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 3);
    CHECK(status == LP_FEASIBILITY_SET_INT_S1);
    CHECK(lp_feasibility_set_int_eq(s, set1));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::union::inv4") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_union_with_status(set1_inv, set2_inv, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 3);
    CHECK(status == LP_FEASIBILITY_SET_INT_S1);
    CHECK(lp_feasibility_set_int_eq(s, set1));
    lp_feasibility_set_int_delete(s);
  }
  lp_feasibility_set_int_delete(set1);
  lp_feasibility_set_int_delete(set1_inv);
  lp_feasibility_set_int_delete(set2);
  lp_feasibility_set_int_delete(set2_inv);

  CHECK_EQ(K.get_internal()->ref_count, 1);
}

TEST_CASE("feasibility_set_int::union::inv_dual") {
  Integer prime(7);
  IntegerRing K(prime, true);

  lp_feasibility_set_int_t *set2 = integer_list({1,2,3}).gen_set(K, false);
  lp_feasibility_set_int_t *set1 = integer_list({2,3}).gen_set(K, false);
  lp_feasibility_set_int_t *set2_inv = integer_list({0,4,5,6}).gen_set(K, true);
  lp_feasibility_set_int_t *set1_inv = integer_list({0,1,4,5,6}).gen_set(K, true);

  SUBCASE("feasibility_set_int::union::inv_dual1") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_union_with_status(set1, set2, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 3);
    CHECK(status == LP_FEASIBILITY_SET_INT_S2);
    CHECK(lp_feasibility_set_int_eq(s, set2));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::union::inv_dual2") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_union_with_status(set1, set2_inv, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 3);
    CHECK(status == LP_FEASIBILITY_SET_INT_S2);
    CHECK(lp_feasibility_set_int_eq(s, set2));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::union::inv_dual3") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_union_with_status(set1_inv, set2, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 3);
    CHECK(status == LP_FEASIBILITY_SET_INT_S2);
    CHECK(lp_feasibility_set_int_eq(s, set2));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::union::inv_dual4") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_union_with_status(set1_inv, set2_inv, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 3);
    CHECK(status == LP_FEASIBILITY_SET_INT_S2);
    CHECK(lp_feasibility_set_int_eq(s, set2));
    lp_feasibility_set_int_delete(s);
  }
  lp_feasibility_set_int_delete(set1);
  lp_feasibility_set_int_delete(set1_inv);
  lp_feasibility_set_int_delete(set2);
  lp_feasibility_set_int_delete(set2_inv);

  CHECK_EQ(K.get_internal()->ref_count, 1);
}

TEST_CASE("feasibility_set_int::union") {
  Integer prime(7);
  IntegerRing K(prime, true);

  lp_feasibility_set_int_t *set1 = integer_list({1,2}).gen_set(K, false);
  lp_feasibility_set_int_t *set2 = integer_list({2,3}).gen_set(K, false);
  lp_feasibility_set_int_t *set1_inv = integer_list({0,3,4,5,6}).gen_set(K, true);
  lp_feasibility_set_int_t *set2_inv = integer_list({0,1,4,5,6}).gen_set(K, true);

  SUBCASE("feasibility_set_int::union1") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_union_with_status(set1, set2, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 3);
    CHECK(status == LP_FEASIBILITY_SET_INT_NEW);
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::union2") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_union_with_status(set1, set2_inv, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 3);
    CHECK(status == LP_FEASIBILITY_SET_INT_NEW);
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::union3") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_union_with_status(set1_inv, set2, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 3);
    CHECK(status == LP_FEASIBILITY_SET_INT_NEW);
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::union4") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_union_with_status(set1_inv, set2_inv, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 3);
    CHECK(status == LP_FEASIBILITY_SET_INT_NEW);
    lp_feasibility_set_int_delete(s);
  }
  lp_feasibility_set_int_delete(set1);
  lp_feasibility_set_int_delete(set1_inv);
  lp_feasibility_set_int_delete(set2);
  lp_feasibility_set_int_delete(set2_inv);

  CHECK_EQ(K.get_internal()->ref_count, 1);
}

TEST_CASE("feasibility_set_int::intersect") {
  Integer prime(7);
  IntegerRing K(prime, true);

  lp_feasibility_set_int_t *set1 = integer_list({1,2}).gen_set(K, false);
  lp_feasibility_set_int_t *set2 = integer_list({2,3}).gen_set(K, false);
  lp_feasibility_set_int_t *set1_inv = integer_list({0,3,4,5,6}).gen_set(K, true);
  lp_feasibility_set_int_t *set2_inv = integer_list({0,1,4,5,6}).gen_set(K, true);

  SUBCASE("feasibility_set_int::intersect1") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(set1, set2, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 1);
    CHECK(status == LP_FEASIBILITY_SET_INT_NEW);
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::intersect2") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(set1, set2_inv, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 1);
    CHECK(status == LP_FEASIBILITY_SET_INT_NEW);
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::intersect3") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(set1_inv, set2, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 1);
    CHECK(status == LP_FEASIBILITY_SET_INT_NEW);
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::intersect4") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(set1_inv, set2_inv, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 1);
    CHECK(status == LP_FEASIBILITY_SET_INT_NEW);
    lp_feasibility_set_int_delete(s);
  }
  lp_feasibility_set_int_delete(set1);
  lp_feasibility_set_int_delete(set1_inv);
  lp_feasibility_set_int_delete(set2);
  lp_feasibility_set_int_delete(set2_inv);

  CHECK_EQ(K.get_internal()->ref_count, 1);
}

TEST_CASE("feasibility_set_int::intersect_wrap_around") {
  Integer prime(3);
  IntegerRing K(prime, true);

  lp_feasibility_set_int_t *set1 = integer_list({1,-1}).gen_set(K, false);
  lp_feasibility_set_int_t *set2 = integer_list({-1}).gen_set(K, false);
  lp_feasibility_set_int_t *set1_inv = integer_list({0}).gen_set(K, true);
  lp_feasibility_set_int_t *set2_inv = integer_list({0,1}).gen_set(K, true);

  SUBCASE("feasibility_set_int::intersect_wrap_around1") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(set1, set2, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 1);
    CHECK(status == LP_FEASIBILITY_SET_INT_S2);
    CHECK(lp_feasibility_set_int_contains(s, Integer(K, -1).get_internal()));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::intersect_wrap_around2") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(set1, set2_inv, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 1);
    CHECK(status == LP_FEASIBILITY_SET_INT_S2);
    CHECK(lp_feasibility_set_int_contains(s, Integer(K, -1).get_internal()));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::intersect_wrap_around3") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(set1_inv, set2, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 1);
    CHECK(status == LP_FEASIBILITY_SET_INT_S2);
    CHECK(lp_feasibility_set_int_contains(s, Integer(K, -1).get_internal()));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::intersect_wrap_around2") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(set1_inv, set2_inv, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 1);
    CHECK(status == LP_FEASIBILITY_SET_INT_S2);
    CHECK(lp_feasibility_set_int_contains(s, Integer(K, -1).get_internal()));
    lp_feasibility_set_int_delete(s);
  }

  lp_feasibility_set_int_delete(set1);
  lp_feasibility_set_int_delete(set1_inv);
  lp_feasibility_set_int_delete(set2);
  lp_feasibility_set_int_delete(set2_inv);
  CHECK_EQ(K.get_internal()->ref_count, 1);
}

TEST_CASE("feasibility_set_int::intersect_empty") {
  Integer prime(7);
  IntegerRing K(prime, true);

  lp_feasibility_set_int_t *set1 = integer_list({1,2}).gen_set(K, false);
  lp_feasibility_set_int_t *set1_inv = integer_list({0,3,4,5,6}).gen_set(K, true);
  lp_feasibility_set_int_t *empty = lp_feasibility_set_int_new_empty(K.get_internal());

  SUBCASE("feasibility_set_int::intersect_empty1") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(set1, empty, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 0);
    CHECK(status == LP_FEASIBILITY_SET_INT_EMPTY);
    CHECK(lp_feasibility_set_int_is_empty(s));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::intersect_empty2") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(empty, set1, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 0);
    CHECK(status == LP_FEASIBILITY_SET_INT_EMPTY);
    CHECK(lp_feasibility_set_int_is_empty(s));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::intersect_empty3") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(set1_inv, empty, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 0);
    CHECK(status == LP_FEASIBILITY_SET_INT_EMPTY);
    CHECK(lp_feasibility_set_int_is_empty(s));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::intersect_empty4") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(empty, set1_inv, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 0);
    CHECK(status == LP_FEASIBILITY_SET_INT_EMPTY);
    CHECK(lp_feasibility_set_int_is_empty(s));
    lp_feasibility_set_int_delete(s);
  }
  lp_feasibility_set_int_delete(set1);
  lp_feasibility_set_int_delete(set1_inv);
  lp_feasibility_set_int_delete(empty);

  CHECK_EQ(K.get_internal()->ref_count, 1);
}

TEST_CASE("feasibility_set_int::intersect_full") {
  Integer prime(7);
  IntegerRing K(prime, true);

  lp_feasibility_set_int_t *set1 = integer_list({1,2}).gen_set(K, false);
  lp_feasibility_set_int_t *set1_inv = integer_list({0,3,4,5,6}).gen_set(K, true);
  lp_feasibility_set_int_t *full = lp_feasibility_set_int_new_full(K.get_internal());

  SUBCASE("feasibility_set_int::intersect::intersect_full1") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(set1, full, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 2);
    CHECK(status == LP_FEASIBILITY_SET_INT_S1);
    CHECK(lp_feasibility_set_int_eq(s, set1));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::intersect::intersect_full2") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(full, set1, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 2);
    CHECK(status == LP_FEASIBILITY_SET_INT_S2);
    CHECK(lp_feasibility_set_int_eq(s, set1));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::intersect::intersect_full3") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(set1_inv, full, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 2);
    CHECK(status == LP_FEASIBILITY_SET_INT_S1);
    CHECK(lp_feasibility_set_int_eq(s, set1));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::intersect::intersect_full4") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_intersect_with_status(full, set1_inv, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 2);
    CHECK(status == LP_FEASIBILITY_SET_INT_S2);
    CHECK(lp_feasibility_set_int_eq(s, set1));
    lp_feasibility_set_int_delete(s);
  }
  lp_feasibility_set_int_delete(set1);
  lp_feasibility_set_int_delete(set1_inv);
  lp_feasibility_set_int_delete(full);

  CHECK_EQ(K.get_internal()->ref_count, 1);
}

TEST_CASE("feasibility_set_int::union_full") {
  Integer prime(7);
  IntegerRing K(prime, true);

  lp_feasibility_set_int_t *set1 = integer_list({1,2}).gen_set(K, false);
  lp_feasibility_set_int_t *set1_inv = integer_list({0,3,4,5,6}).gen_set(K, true);
  lp_feasibility_set_int_t *full = lp_feasibility_set_int_new_full(K.get_internal());

  SUBCASE("feasibility_set_int::union_full1") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_union_with_status(set1, full, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 7);
    CHECK(status == LP_FEASIBILITY_SET_INT_S2);
    CHECK(lp_feasibility_set_int_is_full(s));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::union_full2") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_union_with_status(full, set1, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 7);
    CHECK(status == LP_FEASIBILITY_SET_INT_S1);
    CHECK(lp_feasibility_set_int_is_full(s));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::union_full3") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_union_with_status(set1_inv, full, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 7);
    CHECK(status == LP_FEASIBILITY_SET_INT_S2);
    CHECK(lp_feasibility_set_int_is_full(s));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::union_full4") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_union_with_status(full, set1_inv, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 7);
    CHECK(status == LP_FEASIBILITY_SET_INT_S1);
    CHECK(lp_feasibility_set_int_is_full(s));
    lp_feasibility_set_int_delete(s);
  }
  lp_feasibility_set_int_delete(set1);
  lp_feasibility_set_int_delete(set1_inv);
  lp_feasibility_set_int_delete(full);

  CHECK_EQ(K.get_internal()->ref_count, 1);
}

TEST_CASE("feasibility_set_int::union_empty") {
  Integer prime(7);
  IntegerRing K(prime, true);

  lp_feasibility_set_int_t *set1 = integer_list({1,2}).gen_set(K, false);
  lp_feasibility_set_int_t *set1_inv = integer_list({0,3,4,5,6}).gen_set(K, true);
  lp_feasibility_set_int_t *empty = lp_feasibility_set_int_new_empty(K.get_internal());

  SUBCASE("feasibility_set_int::union_empty1") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_union_with_status(set1, empty, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 2);
    CHECK(status == LP_FEASIBILITY_SET_INT_S1);
    CHECK(lp_feasibility_set_int_eq(s, set1));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::union_empty2") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_union_with_status(empty, set1, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 2);
    CHECK(status == LP_FEASIBILITY_SET_INT_S2);
    CHECK(lp_feasibility_set_int_eq(s, set1));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::union_empty3") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_union_with_status(set1_inv, empty, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 2);
    CHECK(status == LP_FEASIBILITY_SET_INT_S1);
    CHECK(lp_feasibility_set_int_eq(s, set1));
    lp_feasibility_set_int_delete(s);
  }
  SUBCASE("feasibility_set_int::union_empty4") {
    lp_feasibility_set_int_status_t status;
    lp_feasibility_set_int_t *s = lp_feasibility_set_int_union_with_status(empty, set1_inv, &status);
    CHECK(lp_feasibility_set_int_size_approx(s) == 2);
    CHECK(status == LP_FEASIBILITY_SET_INT_S2);
    CHECK(lp_feasibility_set_int_eq(s, set1));
    lp_feasibility_set_int_delete(s);
  }
  lp_feasibility_set_int_delete(set1);
  lp_feasibility_set_int_delete(set1_inv);
  lp_feasibility_set_int_delete(empty);

  CHECK_EQ(K.get_internal()->ref_count, 1);
}

TEST_CASE("feasibility_set_int::size") {
  Integer prime(7);
  IntegerRing K(prime, true);

  lp_feasibility_set_int_t *set1 = integer_list({1,2}).gen_set(K, false);
  lp_feasibility_set_int_t *set1_inv = integer_list({0,3,4,5,6}).gen_set(K, true);
  lp_feasibility_set_int_t *empty = lp_feasibility_set_int_new_empty(K.get_internal());
  lp_feasibility_set_int_t *full = lp_feasibility_set_int_new_full(K.get_internal());

  SUBCASE("feasibility_set_int::size::1") {
    Integer size;
    lp_feasibility_set_int_size(set1, size.get_internal());
    size_t size_approx = lp_feasibility_set_int_size_approx(set1);
    CHECK(size == 2);
    CHECK(size_approx == 2);
  }
  SUBCASE("feasibility_set_int::size::2") {
    Integer size;
    lp_feasibility_set_int_size(set1_inv, size.get_internal());
    size_t size_approx = lp_feasibility_set_int_size_approx(set1_inv);
    CHECK(size == 2);
    CHECK(size_approx == 2);
  }
  SUBCASE("feasibility_set_int::size::full") {
    Integer size;
    lp_feasibility_set_int_size(full, size.get_internal());
    size_t size_approx = lp_feasibility_set_int_size_approx(full);
    CHECK(size == prime);
    CHECK(size_approx == prime);
  }
  SUBCASE("feasibility_set_int::size::empty") {
    Integer size;
    lp_feasibility_set_int_size(empty, size.get_internal());
    size_t size_approx = lp_feasibility_set_int_size_approx(empty);
    CHECK(size == 0);
    CHECK(size_approx == 0);
  }

  lp_feasibility_set_int_delete(set1);
  lp_feasibility_set_int_delete(set1_inv);
  lp_feasibility_set_int_delete(full);
  lp_feasibility_set_int_delete(empty);

  CHECK_EQ(K.get_internal()->ref_count, 1);
}

TEST_CASE("feasibility_set_int::pick") {
  Integer prime(7);
  IntegerRing K(prime, true);

  lp_feasibility_set_int_t *set1 = integer_list({1,2}).gen_set(K, false);
  lp_feasibility_set_int_t *set1_inv = integer_list({0,3,4,5,6}).gen_set(K, true);

  SUBCASE("feasibility_set_int::pick") {
    Integer pick;
    lp_feasibility_set_int_pick_value(set1, pick.get_internal());

    CHECK((pick == 1 || pick == 2));
  }
  SUBCASE("feasibility_set_int::pick_inv") {
    // pick holds a value, so pick_value must assign to it, not construct it
    Integer pick(5);
    lp_feasibility_set_int_pick_value(set1_inv, pick.get_internal());
    CHECK((pick == 1 || pick == 2));
  }

  lp_feasibility_set_int_delete(set1);
  lp_feasibility_set_int_delete(set1_inv);

  CHECK_EQ(K.get_internal()->ref_count, 1);
}

TEST_CASE("feasibility_set_int::constraint_Zp_roots") {
  // Fields of size 1000 or more use the Rabin root finder, which returns
  // the roots in no fixed order. The feasible set must still keep its
  // elements sorted and unique, because lookup uses binary search.
  lp_integer_t prime;
  lp_integer_construct_from_int(lp_Z, &prime, 1019);
  lp_int_ring_t *K = lp_int_ring_create(&prime, 1);
  lp_integer_destruct(&prime);

  lp_variable_db_t *var_db = lp_variable_db_new();
  lp_variable_order_t *var_order = lp_variable_order_new();
  lp_variable_t y = lp_variable_db_new_variable(var_db, "y");
  lp_variable_order_push(var_order, y);
  lp_polynomial_context_t *ctx = lp_polynomial_context_new(K, var_db, var_order);

  // p = -y^3 + y^2 - 2y = -y (y^2 - y + 2), roots 0, -216 and 217 mod 1019
  lp_polynomial_t *p = lp_polynomial_new(ctx);
  const int coeffs[] = { -1, 1, -2 };
  const unsigned degrees[] = { 3, 2, 1 };
  for (int i = 0; i < 3; ++i) {
    lp_integer_t c;
    lp_integer_construct_from_int(K, &c, coeffs[i]);
    lp_polynomial_t *m = lp_polynomial_alloc();
    lp_polynomial_construct_simple(m, ctx, &c, y, degrees[i]);
    lp_polynomial_add(p, p, m);
    lp_polynomial_delete(m);
    lp_integer_destruct(&c);
  }

  lp_assignment_t *M = lp_assignment_new(var_db);
  const int roots[] = { 0, -216, 217 };

  SUBCASE("feasibility_set_int::constraint_Zp_roots::ne") {
    lp_feasibility_set_int_t *set = lp_polynomial_constraint_get_feasible_set_Zp(p, LP_SGN_NE_0, 0, M);
    CHECK(set->inverted);
    CHECK_EQ(set->size, 3);
    for (size_t i = 1; i < set->size; ++i) {
      CHECK(lp_integer_cmp(lp_Z, set->elements + i - 1, set->elements + i) < 0);
    }
    for (int r : roots) {
      Integer v(r);
      CHECK_FALSE(lp_feasibility_set_int_contains(set, v.get_internal()));
    }
    Integer pick;
    lp_feasibility_set_int_pick_value(set, pick.get_internal());
    CHECK((pick != 0 && pick != -216 && pick != 217));
    lp_feasibility_set_int_delete(set);
  }
  SUBCASE("feasibility_set_int::constraint_Zp_roots::eq") {
    lp_feasibility_set_int_t *set = lp_polynomial_constraint_get_feasible_set_Zp(p, LP_SGN_EQ_0, 0, M);
    CHECK_FALSE(set->inverted);
    CHECK_EQ(set->size, 3);
    for (size_t i = 1; i < set->size; ++i) {
      CHECK(lp_integer_cmp(lp_Z, set->elements + i - 1, set->elements + i) < 0);
    }
    for (int r : roots) {
      Integer v(r);
      CHECK(lp_feasibility_set_int_contains(set, v.get_internal()));
    }
    lp_feasibility_set_int_delete(set);
  }
  SUBCASE("feasibility_set_int::constraint_Zp_roots::no_roots") {
    // q = y^2 + 1 has no roots mod 1019, because 1019 = 3 mod 4
    lp_polynomial_t *q = lp_polynomial_new(ctx);
    const unsigned q_degrees[] = { 2, 0 };
    for (int i = 0; i < 2; ++i) {
      lp_integer_t c;
      lp_integer_construct_from_int(K, &c, 1);
      lp_polynomial_t *m = lp_polynomial_alloc();
      lp_polynomial_construct_simple(m, ctx, &c, y, q_degrees[i]);
      lp_polynomial_add(q, q, m);
      lp_polynomial_delete(m);
      lp_integer_destruct(&c);
    }
    lp_feasibility_set_int_t *eq = lp_polynomial_constraint_get_feasible_set_Zp(q, LP_SGN_EQ_0, 0, M);
    lp_feasibility_set_int_t *ne = lp_polynomial_constraint_get_feasible_set_Zp(q, LP_SGN_NE_0, 0, M);
    CHECK(lp_feasibility_set_int_is_empty(eq));
    CHECK(lp_feasibility_set_int_is_full(ne));
    lp_feasibility_set_int_delete(eq);
    lp_feasibility_set_int_delete(ne);
    lp_polynomial_delete(q);
  }
  SUBCASE("feasibility_set_int::constraint_Zp_roots::degree_0") {
    // q = x*y with y = 0 is the zero polynomial in x
    lp_variable_t x = lp_variable_db_new_variable(var_db, "x");
    lp_variable_order_push(var_order, x);
    Integer one(1);
    lp_polynomial_t *q = lp_polynomial_alloc();
    lp_polynomial_construct_simple(q, ctx, one.get_internal(), x, 1);
    lp_polynomial_t *m = lp_polynomial_alloc();
    lp_polynomial_construct_simple(m, ctx, one.get_internal(), y, 1);
    lp_polynomial_mul(q, q, m);
    lp_polynomial_delete(m);
    lp_value_t zero;
    lp_value_construct_int(&zero, 0);
    lp_assignment_set_value(M, y, &zero);
    lp_value_destruct(&zero);
    lp_feasibility_set_int_t *eq = lp_polynomial_constraint_get_feasible_set_Zp(q, LP_SGN_EQ_0, 0, M);
    lp_feasibility_set_int_t *ne = lp_polynomial_constraint_get_feasible_set_Zp(q, LP_SGN_NE_0, 0, M);
    CHECK(lp_feasibility_set_int_is_full(eq));
    CHECK(lp_feasibility_set_int_is_empty(ne));
    lp_feasibility_set_int_delete(eq);
    lp_feasibility_set_int_delete(ne);
    lp_polynomial_delete(q);
  }

  lp_assignment_delete(M);
  lp_polynomial_delete(p);
  lp_polynomial_context_detach(ctx);
  lp_variable_order_detach(var_order);
  lp_variable_db_detach(var_db);
  lp_int_ring_detach(K);
}
