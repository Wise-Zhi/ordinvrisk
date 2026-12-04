\name{read_params_json}
\alias{read_params_json}
\title{Read a Numeric Parameter JSON File}
\description{Can a web-tool parameter file be used in R? Reads the minimal numeric schema without an additional JSON package.}
\usage{read_params_json(path)}
\arguments{\item{path}{The path to a UTF-8 JSON file containing a bare parameter object or an object with params, n_r, and n_f.}}
\value{A validated parameter list for a bare object, or a list of params (validated parameters), n_r (reference size), and n_f (focal size) for a wrapped object. Both sizes are required in a wrapped object.}
\details{Supports numeric values, arrays, and objects with alphanumeric or underscore keys. Supply optional \code{lambda_f} as an array of numbers and \code{tau_f} as an array of item threshold rows. The optional string fields accept \code{link = "probit"} and \code{distribution = "normal"}. Other string values, logical values, null, duplicate keys, nonfinite numbers, and invalid JSON cause an English error.}
\examples{
path <- tempfile(fileext = ".json")
writeLines('{"lambda":[0.7],"tau":[[0]],"theta_f":[2]}', path)
read_params_json(path)
}
