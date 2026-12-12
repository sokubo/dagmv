# dag_parse(): dagitty-style syntax, including the two 0.1.0 regressions
# (attribute node followed by an edge on one statement; attributes attached
# to nodes inside edge statements).

edge_labels <- function(g) paste(g$edges[, 1], "->", g$edges[, 2])

test_that("attribute node followed by an edge on the same statement is split (0.1.0 regression)", {
  g <- dag_parse("dag { U1 [latent]  Z1 -> X ; X -> Y ; Z1 -> Y ; U1 -> X }")
  expect_setequal(g$nodes, c("U1", "Z1", "X", "Y"))
  expect_false(any(grepl("\\s", g$nodes)))          # no bogus "U1   Z1" node
  expect_identical(g$latent, "U1")
  expect_setequal(edge_labels(g), c("Z1 -> X", "X -> Y", "Z1 -> Y", "U1 -> X"))
  expect_identical(dag_nodes(g, observed_only = TRUE), c("Z1", "X", "Y"))
  # the latent attribute must actually bite in the adjustment engine
  expect_false(adjustment_valid(g, "U1", "X", "Y"))
  expect_true(adjustment_valid(g, "Z1", "X", "Y"))
})

test_that("attributes inside edge statements are recorded and stripped (0.1.0 regression)", {
  g <- dag_parse("dag { A [exposure] -> Y [outcome] ; U [latent] -> A ; U -> Y }")
  expect_setequal(g$nodes, c("A", "Y", "U"))
  expect_identical(g$exposure, "A")
  expect_identical(g$outcome, "Y")
  expect_identical(g$latent, "U")
  expect_setequal(edge_labels(g), c("A -> Y", "U -> A", "U -> Y"))
  # defaults taken from the tags
  expect_identical(forbidden_set(g), c("Y", "A"))
  expect_false(adjustment_valid(g, character(0)))
})

test_that("attributes on the reversed-arrow side and in chains are handled", {
  g <- dag_parse("dag { Y [outcome] <- X [exposure] <- Z [latent] -> Y }")
  expect_setequal(g$nodes, c("Y", "X", "Z"))
  expect_identical(g$exposure, "X"); expect_identical(g$outcome, "Y")
  expect_identical(g$latent, "Z")
  expect_setequal(edge_labels(g), c("X -> Y", "Z -> X", "Z -> Y"))
})

test_that("whitespace-separated dagitty statements on one line parse", {
  g <- dag_parse("dag { X [exposure] Y [outcome] U [latent] U -> X U -> Y X -> Y Z -> X Z -> Y }")
  expect_setequal(g$nodes, c("X", "Y", "U", "Z"))
  expect_identical(g$latent, "U")
  expect_identical(g$exposure, "X"); expect_identical(g$outcome, "Y")
  expect_equal(nrow(g$edges), 5)
})

test_that("previous syntax is parsed identically", {
  g <- dag_parse("dag { Z -> X ; Z -> Y ; X -> Y }")
  expect_identical(g$nodes, c("Z", "X", "Y"))
  expect_identical(g$latent, character(0))
  expect_identical(unname(g$edges), matrix(c("Z", "Z", "X", "X", "Y", "Y"), ncol = 2))
  expect_identical(colnames(g$edges), c("from", "to"))
  expect_true(is.na(g$exposure)); expect_true(is.na(g$outcome))

  g2 <- dag_parse("dag {\nA -> B -> C <- D\nE\nF [unobserved]\n}")
  expect_identical(g2$nodes, c("A", "B", "C", "D", "E", "F"))
  expect_identical(g2$latent, "F")
  expect_setequal(edge_labels(g2), c("A -> B", "B -> C", "D -> C"))

  # separate declaration statements, as in the 0.1.0 battery
  g3 <- dag_parse("dag { U1 [latent] ; U2 [latent] ;
                         U1 -> Z ; U2 -> Z ; U1 -> X ; U2 -> Y ; X -> Y }")
  expect_setequal(g3$latent, c("U1", "U2"))
  expect_equal(nrow(g3$edges), 5)
})

test_that("non-role attributes are ignored, multi-attribute blocks work, quotes are stripped", {
  g <- dag_parse('dag { A [pos="1,2"] ; B [latent,pos="0,1"] ; "C" [exposure] -> "D" [outcome] }')
  expect_identical(g$nodes, c("A", "B", "C", "D"))
  expect_identical(g$latent, "B")
  expect_identical(g$exposure, "C"); expect_identical(g$outcome, "D")
})

test_that("duplicate edges collapse and declared-only nodes are kept", {
  g <- dag_parse("dag { A -> B ; A -> B ; C }")
  expect_equal(nrow(g$edges), 1)
  expect_identical(g$nodes, c("A", "B", "C"))
})

test_that("malformed input errors clearly", {
  expect_error(dag_parse("dag { A -> B ; B -> A }"), "cycle")
  expect_error(dag_parse("dag { A -> A }"), "Self-loops")
  expect_error(dag_parse("dag { A <-> B }"), "Unsupported edge type")
  expect_error(dag_parse("dag { A -- B }"), "Unsupported edge type")
  expect_error(dag_parse("dag { A -> }"), "Malformed edge statement")
  expect_error(dag_parse("dag { [latent] A }"), "not attached to a node")
})

test_that("print method runs", {
  g <- dag_parse("dag { U [latent] -> X -> Y }")
  expect_output(print(g), "latent: U")
  expect_output(print(g), "X -> Y")
})

test_that("two nodes tagged [exposure] or [outcome] are an error", {
  # before 0.1.4 the last tag won silently
  expect_error(dag_parse("dag { A [exposure] ; B [exposure] ; A -> Y ; B -> Y }"),
               "More than one node is tagged \\[exposure\\]: A, B")
  expect_error(dag_parse("dag { X [exposure] -> Y1 [outcome] ; X -> Y2 [outcome] }"),
               "More than one node is tagged \\[outcome\\]: Y1, Y2")
  # repeating the tag on the same node is harmless
  g <- dag_parse("dag { X [exposure] ; X [exposure] -> Y [outcome] }")
  expect_identical(g$exposure, "X")
  expect_identical(g$outcome, "Y")
})
