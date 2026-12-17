Class <- function(object, newdata, ...)
    UseMethod("Class")

Class.rpart <- function(object, newdata, ...)
    predict(object, newdata, type = "class")

Class.bagRpart <- function(object, newdata, ...)
    predict(object, newdata)

Class.randomForest <- predict

Class.glm <- function(object, newdata, ...) {
  ## only applies for binomial glms and symmetric link fns
  predict(object,newdata) > 0
}
