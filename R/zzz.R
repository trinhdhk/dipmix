.onLoad <- function(libname, pkgname) {
  # Dispatch consistently when several family packages are loaded. Their
  # older versions may not provide an S3 combine generic.
  classes <- c("dipmix")
  # Give each partner's callback its own environment.
  for (partner in c("joinme", "joinmeTMB", "mlcm")) local({
    # Save this iteration's package name for use after the loop has ended.
    target <- partner

    # Accept the arguments R supplies to package hooks. This callback needs none.
    register <- function(...) {
      # A saved hook can still run after the supplying package has been unloaded.
      if (!isNamespaceLoaded(pkgname)) return(invisible(NULL))

      # Find the partner's namespace even if it is loaded without library().
      namespace <- asNamespace(target)
      # Older partner versions may have no exported combine() generic.
      if (!"combine" %in% getNamespaceExports(namespace)) return(invisible(NULL))

      # Register one method for each class defined by this package with the partner's generic.
      for (class in classes) {
        # Look up the combine method for this class in the supplying package itself.
        method <- get(sprintf("combine.%s", class), asNamespace(pkgname), inherits = FALSE)
        # Tell R which function to call when this generic receives that class.
        registerS3method("combine", class, method, envir = namespace)
      }
    }

    # Identify the event R signals when this partner's namespace loads.
    event <- packageEvent(target, "onLoad")
    # Mark the current package as the package that supplied this callback.
    attr(register, "combine_provider") <- pkgname
    # Check the existing callbacks for one supplied by this package.
    registered <- vapply(getHook(event), function(hook)
      identical(attr(hook, "combine_provider"), pkgname), logical(1))

    # If this package loads first, register its methods when the partner loads later.
    # Keep one callback per partner so reloading this package adds no duplicates.
    if (!any(registered)) setHook(event, register)
    # If the partner is already loaded, register the methods now.
    if (isNamespaceLoaded(target)) register()
  })
}

#' Export package objects when a condition is met
#'
#' @param package Package name or namespace environment.
#' @param objects Character vector naming objects to export.
#' @param condition A condition that enables the exports when it is exactly
#'   `TRUE`. Otherwise no exports are added.
#' @return Invisibly, the names added, or an empty character vector.
#' @details Call this helper from the package's `.onLoad()` hook. R seals the
#'   namespace after the hook finishes. Read options or environment variables
#'   in the hook so each fresh R session can choose its exports. Declare
#'   unconditional exports in NAMESPACE.
#' @examples
#' \dontrun{
#' .onLoad <- function(libname, pkgname) {
#'   enabled <- Sys.getenv("MY_PACKAGE_EXPERIMENTAL") == "1"
#'   conditional_export(pkgname, "experimental_fit", enabled)
#' }
#' }
#' @keywords internal
conditional_export <- function(package, objects, condition) {
  if (!isTRUE(condition)) return(invisible(character()))
  if (!is.character(objects) || anyNA(objects) || any(!nzchar(objects))) {
    stop("objects must contain non-empty export names.", call. = FALSE)
  }
  namespace <- asNamespace(package)
  # Skip names added by earlier calls in this load hook.
  added <- setdiff(objects, getNamespaceExports(namespace))
  if (length(added)) namespaceExport(namespace, added)
  invisible(added)
}
