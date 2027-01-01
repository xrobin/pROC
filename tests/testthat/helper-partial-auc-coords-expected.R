# coords() results for the "best" / "local maximas" (and smooth "all") special
# values restricted to a partial AUC window, recorded from develop before the window
# filters of coords() used roc_utils_partial_auc_window() (issue #145). The
# smooth values are computed from the parameters of the fit.
partial_auc_coords_expected <-
  list(`s100b/specificity/between/local maximas` = structure(c(
    0.902777777777778,
    0.930555555555556, 0.390243902439024, 0.341463414634146, 0.435,
    0.465
  ), dim = 2:3), `s100b/specificity/between/best youden` = structure(c(
    0.902777777777778,
    0.390243902439024, 0.435
  ), dim = c(1L, 3L)), `s100b/specificity/between/best closest.topleft` = structure(c(
    0.902777777777778,
    0.390243902439024, 0.435
  ), dim = c(1L, 3L)), `s100b/specificity/on.points/local maximas` = structure(c(
    0.138888888888889,
    0.305555555555556, 0.541666666666667, 0.694444444444444, 0.805555555555556,
    0.819444444444444, 0.833333333333333, 0.875, 0.888888888888889,
    0.902777777777778, 0.958333333333333, 0.972222222222222, 0.975609756097561,
    0.878048780487805, 0.75609756097561, 0.658536585365854, 0.634146341463415,
    0.585365853658537, 0.51219512195122, 0.439024390243902, 0.414634146341463,
    0.390243902439024, 0.341463414634146, 0.317073170731707, 0.065,
    0.085, 0.115, 0.155, 0.205, 0.245, 0.29, 0.345, 0.395, 0.435,
    0.475, 0.485
  ), dim = c(12L, 3L)), `s100b/specificity/on.points/best youden` = structure(c(
    0.805555555555556,
    0.634146341463415, 0.205
  ), dim = c(1L, 3L)), `s100b/specificity/on.points/best closest.topleft` = structure(c(
    0.805555555555556,
    0.634146341463415, 0.205
  ), dim = c(1L, 3L)), `s100b/specificity/hi.on.point/local maximas` = structure(c(
    0.138888888888889,
    0.305555555555556, 0.541666666666667, 0.694444444444444, 0.805555555555556,
    0.819444444444444, 0.833333333333333, 0.875, 0.888888888888889,
    0.902777777777778, 0.958333333333333, 0.972222222222222, 0.975609756097561,
    0.878048780487805, 0.75609756097561, 0.658536585365854, 0.634146341463415,
    0.585365853658537, 0.51219512195122, 0.439024390243902, 0.414634146341463,
    0.390243902439024, 0.341463414634146, 0.317073170731707, 0.065,
    0.085, 0.115, 0.155, 0.205, 0.245, 0.29, 0.345, 0.395, 0.435,
    0.475, 0.485
  ), dim = c(12L, 3L)), `s100b/specificity/hi.on.point/best youden` = structure(c(
    0.805555555555556,
    0.634146341463415, 0.205
  ), dim = c(1L, 3L)), `s100b/specificity/hi.on.point/best closest.topleft` = structure(c(
    0.805555555555556,
    0.634146341463415, 0.205
  ), dim = c(1L, 3L)), `s100b/sensitivity/between/local maximas` = structure(c(
    0.222222222222222,
    0.902439024390244, 0.075
  ), dim = c(1L, 3L)), `s100b/sensitivity/between/best youden` = structure(c(
    0.222222222222222,
    0.902439024390244, 0.075
  ), dim = c(1L, 3L)), `s100b/sensitivity/between/best closest.topleft` = structure(c(
    0.222222222222222,
    0.902439024390244, 0.075
  ), dim = c(1L, 3L)), `s100b/sensitivity/on.points/local maximas` = structure(c(
    0.138888888888889,
    0.305555555555556, 0.541666666666667, 0.694444444444444, 0.805555555555556,
    0.819444444444444, 0.833333333333333, 0.875, 0.888888888888889,
    0.902777777777778, 0.958333333333333, 0.972222222222222, 1, 0.975609756097561,
    0.878048780487805, 0.75609756097561, 0.658536585365854, 0.634146341463415,
    0.585365853658537, 0.51219512195122, 0.439024390243902, 0.414634146341463,
    0.390243902439024, 0.341463414634146, 0.317073170731707, 0.292682926829268,
    0.065, 0.085, 0.115, 0.155, 0.205, 0.245, 0.29, 0.345, 0.395,
    0.435, 0.475, 0.485, 0.51
  ), dim = c(13L, 3L)), `s100b/sensitivity/on.points/best youden` = structure(c(
    0.805555555555556,
    0.634146341463415, 0.205
  ), dim = c(1L, 3L)), `s100b/sensitivity/on.points/best closest.topleft` = structure(c(
    0.805555555555556,
    0.634146341463415, 0.205
  ), dim = c(1L, 3L)), `s100b/sensitivity/hi.on.point/local maximas` = structure(c(
    0.138888888888889,
    0.305555555555556, 0.541666666666667, 0.694444444444444, 0.805555555555556,
    0.819444444444444, 0.833333333333333, 0.875, 0.888888888888889,
    0.902777777777778, 0.958333333333333, 0.972222222222222, 1, 0.975609756097561,
    0.878048780487805, 0.75609756097561, 0.658536585365854, 0.634146341463415,
    0.585365853658537, 0.51219512195122, 0.439024390243902, 0.414634146341463,
    0.390243902439024, 0.341463414634146, 0.317073170731707, 0.292682926829268,
    0.065, 0.085, 0.115, 0.155, 0.205, 0.245, 0.29, 0.345, 0.395,
    0.435, 0.475, 0.485, 0.51
  ), dim = c(13L, 3L)), `s100b/sensitivity/hi.on.point/best youden` = structure(c(
    0.805555555555556,
    0.634146341463415, 0.205
  ), dim = c(1L, 3L)), `s100b/sensitivity/hi.on.point/best closest.topleft` = structure(c(
    0.805555555555556,
    0.634146341463415, 0.205
  ), dim = c(1L, 3L)), `s100b.percent/specificity/between/local maximas` = structure(c(
    90.2777777777778,
    93.0555555555556, 39.0243902439024, 34.1463414634146, 0.435,
    0.465
  ), dim = 2:3), `s100b.percent/specificity/between/best youden` = structure(c(
    90.2777777777778,
    39.0243902439024, 0.435
  ), dim = c(1L, 3L)), `s100b.percent/specificity/between/best closest.topleft` = structure(c(
    90.2777777777778,
    39.0243902439024, 0.435
  ), dim = c(1L, 3L)), `s100b.percent/specificity/on.points/local maximas` = structure(c(
    13.8888888888889,
    30.5555555555556, 54.1666666666667, 69.4444444444444, 80.5555555555556,
    81.9444444444444, 83.3333333333333, 87.5, 88.8888888888889, 90.2777777777778,
    95.8333333333333, 97.2222222222222, 97.5609756097561, 87.8048780487805,
    75.609756097561, 65.8536585365854, 63.4146341463415, 58.5365853658537,
    51.219512195122, 43.9024390243902, 41.4634146341463, 39.0243902439024,
    34.1463414634146, 31.7073170731707, 0.065, 0.085, 0.115, 0.155,
    0.205, 0.245, 0.29, 0.345, 0.395, 0.435, 0.475, 0.485
  ), dim = c(
    12L,
    3L
  )), `s100b.percent/specificity/on.points/best youden` = structure(c(
    80.5555555555556,
    63.4146341463415, 0.205
  ), dim = c(1L, 3L)), `s100b.percent/specificity/on.points/best closest.topleft` = structure(c(
    80.5555555555556,
    63.4146341463415, 0.205
  ), dim = c(1L, 3L)), `s100b.percent/specificity/hi.on.point/local maximas` = structure(c(
    13.8888888888889,
    30.5555555555556, 54.1666666666667, 69.4444444444444, 80.5555555555556,
    81.9444444444444, 83.3333333333333, 87.5, 88.8888888888889, 90.2777777777778,
    95.8333333333333, 97.2222222222222, 97.5609756097561, 87.8048780487805,
    75.609756097561, 65.8536585365854, 63.4146341463415, 58.5365853658537,
    51.219512195122, 43.9024390243902, 41.4634146341463, 39.0243902439024,
    34.1463414634146, 31.7073170731707, 0.065, 0.085, 0.115, 0.155,
    0.205, 0.245, 0.29, 0.345, 0.395, 0.435, 0.475, 0.485
  ), dim = c(
    12L,
    3L
  )), `s100b.percent/specificity/hi.on.point/best youden` = structure(c(
    80.5555555555556,
    63.4146341463415, 0.205
  ), dim = c(1L, 3L)), `s100b.percent/specificity/hi.on.point/best closest.topleft` = structure(c(
    80.5555555555556,
    63.4146341463415, 0.205
  ), dim = c(1L, 3L)), `s100b.percent/sensitivity/between/local maximas` = structure(c(
    22.2222222222222,
    90.2439024390244, 0.075
  ), dim = c(1L, 3L)), `s100b.percent/sensitivity/between/best youden` = structure(c(
    22.2222222222222,
    90.2439024390244, 0.075
  ), dim = c(1L, 3L)), `s100b.percent/sensitivity/between/best closest.topleft` = structure(c(
    22.2222222222222,
    90.2439024390244, 0.075
  ), dim = c(1L, 3L)), `s100b.percent/sensitivity/on.points/local maximas` = structure(c(
    13.8888888888889,
    30.5555555555556, 54.1666666666667, 69.4444444444444, 80.5555555555556,
    81.9444444444444, 83.3333333333333, 87.5, 88.8888888888889, 90.2777777777778,
    95.8333333333333, 97.2222222222222, 100, 97.5609756097561, 87.8048780487805,
    75.609756097561, 65.8536585365854, 63.4146341463415, 58.5365853658537,
    51.219512195122, 43.9024390243902, 41.4634146341463, 39.0243902439024,
    34.1463414634146, 31.7073170731707, 29.2682926829268, 0.065,
    0.085, 0.115, 0.155, 0.205, 0.245, 0.29, 0.345, 0.395, 0.435,
    0.475, 0.485, 0.51
  ), dim = c(13L, 3L)), `s100b.percent/sensitivity/on.points/best youden` = structure(c(
    80.5555555555556,
    63.4146341463415, 0.205
  ), dim = c(1L, 3L)), `s100b.percent/sensitivity/on.points/best closest.topleft` = structure(c(
    80.5555555555556,
    63.4146341463415, 0.205
  ), dim = c(1L, 3L)), `s100b.percent/sensitivity/hi.on.point/local maximas` = structure(c(
    13.8888888888889,
    30.5555555555556, 54.1666666666667, 69.4444444444444, 80.5555555555556,
    81.9444444444444, 83.3333333333333, 87.5, 88.8888888888889, 90.2777777777778,
    95.8333333333333, 97.2222222222222, 100, 97.5609756097561, 87.8048780487805,
    75.609756097561, 65.8536585365854, 63.4146341463415, 58.5365853658537,
    51.219512195122, 43.9024390243902, 41.4634146341463, 39.0243902439024,
    34.1463414634146, 31.7073170731707, 29.2682926829268, 0.065,
    0.085, 0.115, 0.155, 0.205, 0.245, 0.29, 0.345, 0.395, 0.435,
    0.475, 0.485, 0.51
  ), dim = c(13L, 3L)), `s100b.percent/sensitivity/hi.on.point/best youden` = structure(c(
    80.5555555555556,
    63.4146341463415, 0.205
  ), dim = c(1L, 3L)), `s100b.percent/sensitivity/hi.on.point/best closest.topleft` = structure(c(
    80.5555555555556,
    63.4146341463415, 0.205
  ), dim = c(1L, 3L)), `ties/specificity/on.points/local maximas` = structure(c(
    0.5,
    0.75, 1, 0.75, 2.5, 3.5
  ), dim = 2:3), `ties/specificity/on.points/best youden` = structure(c(
    0.5,
    0.75, 1, 0.75, 2.5, 3.5
  ), dim = 2:3), `ties/specificity/on.points/best closest.topleft` = structure(c(
    0.75,
    0.75, 3.5
  ), dim = c(1L, 3L)), `ties/specificity/hi.on.point/local maximas` = structure(c(
    0.5,
    0.75, 1, 0.75, 2.5, 3.5
  ), dim = 2:3), `ties/specificity/hi.on.point/best youden` = structure(c(
    0.5,
    0.75, 1, 0.75, 2.5, 3.5
  ), dim = 2:3), `ties/specificity/hi.on.point/best closest.topleft` = structure(c(
    0.75,
    0.75, 3.5
  ), dim = c(1L, 3L)), `ties/sensitivity/on.points/local maximas` = structure(c(
    0.75,
    1, 0.75, 0.25, 3.5, 5.5
  ), dim = 2:3), `ties/sensitivity/on.points/best youden` = structure(c(
    0.75,
    0.75, 3.5
  ), dim = c(1L, 3L)), `ties/sensitivity/on.points/best closest.topleft` = structure(c(
    0.75,
    0.75, 3.5
  ), dim = c(1L, 3L)), `ties/sensitivity/hi.on.point/local maximas` = structure(c(
    0.75,
    1, 0.75, 0.25, 3.5, 5.5
  ), dim = 2:3), `ties/sensitivity/hi.on.point/best youden` = structure(c(
    0.75,
    0.75, 3.5
  ), dim = c(1L, 3L)), `ties/sensitivity/hi.on.point/best closest.topleft` = structure(c(
    0.75,
    0.75, 3.5
  ), dim = c(1L, 3L)), `wfns.ordered/specificity/between/local maximas` = structure(c(
    "0.9444444",
    "0.4390244", "5"
  ), dim = c(1L, 3L)), `wfns.ordered/specificity/between/best youden` = structure(c(
    "0.9444444",
    "0.4390244", "5"
  ), dim = c(1L, 3L)), `wfns.ordered/specificity/between/best closest.topleft` = structure(c(
    "0.9444444",
    "0.4390244", "5"
  ), dim = c(1L, 3L)), `wfns.ordered/specificity/on.points/local maximas` = structure(c(
    "0.5138889",
    "0.8333333", "0.9444444", "0.9512195", "0.6341463", "0.4390244",
    "2", "4", "5"
  ), dim = c(3L, 3L)), `wfns.ordered/specificity/on.points/best youden` = structure(c(
    "0.8333333",
    "0.6341463", "4"
  ), dim = c(1L, 3L)), `wfns.ordered/specificity/on.points/best closest.topleft` = structure(c(
    "0.7916667",
    "0.6585366", "3"
  ), dim = c(1L, 3L)), `wfns.ordered/specificity/hi.on.point/local maximas` = structure(c(
    "0.5138889",
    "0.8333333", "0.9444444", "0.9512195", "0.6341463", "0.4390244",
    "2", "4", "5"
  ), dim = c(3L, 3L)), `wfns.ordered/specificity/hi.on.point/best youden` = structure(c(
    "0.8333333",
    "0.6341463", "4"
  ), dim = c(1L, 3L)), `wfns.ordered/specificity/hi.on.point/best closest.topleft` = structure(c(
    "0.7916667",
    "0.6585366", "3"
  ), dim = c(1L, 3L)), `wfns.ordered/sensitivity/on.points/local maximas` = structure(c(
    "0.5138889",
    "0.8333333", "0.9444444", "0.9512195", "0.6341463", "0.4390244",
    "2", "4", "5"
  ), dim = c(3L, 3L)), `wfns.ordered/sensitivity/on.points/best youden` = structure(c(
    "0.8333333",
    "0.6341463", "4"
  ), dim = c(1L, 3L)), `wfns.ordered/sensitivity/on.points/best closest.topleft` = structure(c(
    "0.7916667",
    "0.6585366", "3"
  ), dim = c(1L, 3L)), `wfns.ordered/sensitivity/hi.on.point/local maximas` = structure(c(
    "0.5138889",
    "0.8333333", "0.9444444", "0.9512195", "0.6341463", "0.4390244",
    "2", "4", "5"
  ), dim = c(3L, 3L)), `wfns.ordered/sensitivity/hi.on.point/best youden` = structure(c(
    "0.8333333",
    "0.6341463", "4"
  ), dim = c(1L, 3L)), `wfns.ordered/sensitivity/hi.on.point/best closest.topleft` = structure(c(
    "0.7916667",
    "0.6585366", "3"
  ), dim = c(1L, 3L)), `smooth/specificity/0.99-0.9/all` = structure(c(
    0.9, 0.928929451609552, 0.953709512749004, 0.971699793455854,
    0.984123969347553, 0.99, 0.468075219364906, 0.421052631578947,
    0.368421052631579, 0.315789473684211, 0.263157894736842, 0.227245440241153
  ), dim = c(6L, 2L)), `smooth/specificity/0.99-0.9/best youden` = structure(c(
    0.9, 0.468075219364906
  ), dim = c(1L, 2L)), `smooth/specificity/0.99-0.9/best closest.topleft` = structure(c(
    0.9, 0.468075219364906
  ), dim = c(1L, 2L)), `smooth/specificity/0.93-0.91/all` = structure(c(
    0.91, 0.928929451609552, 0.93, 0.453052702196567,
    0.421052631578947, 0.4190719756456
  ), dim = c(3L, 2L)), `smooth/specificity/0.93-0.91/best youden` = structure(c(
    0.91, 0.453052702196567
  ), dim = c(1L, 2L)), `smooth/specificity/0.93-0.91/best closest.topleft` = structure(c(
    0.91, 0.453052702196567
  ), dim = c(1L, 2L)), `smooth/sensitivity/0.99-0.9/all` = structure(c(
    0.00651023135401872, 0.0841102152633459, 0.198027836062243, 0.99,
    0.947368421052632, 0.9
  ), dim = c(3L, 2L)), `smooth/sensitivity/0.99-0.9/best youden` = structure(c(
    0.198027836062243, 0.9
  ), dim = c(1L, 2L)), `smooth/sensitivity/0.99-0.9/best closest.topleft` = structure(c(
    0.198027836062243, 0.9
  ), dim = c(1L, 2L)), `smooth/sensitivity/0.93-0.91/all` = structure(c(
    0.124544921540767, 0.173273776577818, 0.93, 0.91
  ), dim = c(2L, 2L)), `smooth/sensitivity/0.93-0.91/best youden` = structure(c(
    0.173273776577818, 0.91
  ), dim = c(1L, 2L)), `smooth/sensitivity/0.93-0.91/best closest.topleft` = structure(c(
    0.173273776577818, 0.91
  ), dim = c(1L, 2L)))
